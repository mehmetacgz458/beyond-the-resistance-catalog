"""Tests for the cohort definitions and the lineage-grouped split."""

import pandas as pd
import pytest

from src.data import build_groups, grouped_split
from src.datasets import DATASETS, country_of, select_rows


def frame(locations, clusters=None):
    n = len(locations)
    return pd.DataFrame({
        "BioSample": [f"SAMN{i:08d}" for i in range(n)],
        "Location": locations,
        "SNP cluster": clusters if clusters is not None else [None] * n,
    })


# --- Location parsing -----------------------------------------------------

def test_country_of_handles_every_separator_spelling():
    """NCBI writes the country alone, with a colon, or with a spaced colon."""
    assert country_of("USA") == "USA"
    assert country_of("USA:Boston") == "USA"
    assert country_of("USA: California") == "USA"
    assert country_of("Viet Nam") == "Viet Nam"


def test_country_of_treats_a_missing_location_as_unknown():
    assert country_of(None) == ""
    assert country_of(float("nan")) == ""


# --- Cohort selection -----------------------------------------------------

def test_the_two_cohorts_do_not_overlap():
    """An isolate must not be able to train one cohort's model and serve as
    held-out data for the other's, which would reintroduce the leakage the
    cross-cohort comparison is meant to avoid."""
    df = frame(["USA:Boston", "USA", "Tunisia: Sfax", "Brazil", None])
    usa = set(select_rows("usa", df)["BioSample"])
    other = set(select_rows("non-usa", df)["BioSample"])
    assert usa & other == set()


def test_isolates_without_a_location_are_in_neither_cohort():
    """229 isolates have no location. Putting them in "non-USA" would label
    them by an absence of evidence rather than by where they came from."""
    df = frame(["USA", "Brazil", None, float("nan")])
    assert len(select_rows("usa", df)) == 1
    assert len(select_rows("non-usa", df)) == 1
    assert len(select_rows("global", df)) == 4


def test_global_keeps_every_isolate():
    df = frame(["USA", "Brazil", None])
    assert len(select_rows("global", df)) == len(df)


def test_every_dataset_declares_a_label_and_a_note():
    for name, spec in DATASETS.items():
        assert spec["label"], name
        assert spec["note"], name


# --- Lineage-grouped split ------------------------------------------------

def test_split_never_puts_a_lineage_on_both_sides():
    """The whole point of the split. A random split would put near-identical
    isolates in train and test, and the held-out score would measure
    memorisation."""
    clusters = [f"PDS{i // 4:04d}" for i in range(200)]
    groups = build_groups(frame([None] * 200, clusters))
    train, test = grouped_split(groups, test_size=0.2, seed=0)
    assert set(groups.loc[train]) & set(groups.loc[test]) == set()


def test_split_covers_every_isolate_exactly_once():
    groups = build_groups(frame([None] * 120, [f"PDS{i // 3:04d}" for i in range(120)]))
    train, test = grouped_split(groups, test_size=0.2, seed=0)
    assert len(train) + len(test) == len(groups)
    assert set(train) | set(test) == set(groups.index)


def test_split_is_reproducible_for_a_seed():
    """The seed is fixed in advance so the held-out set cannot be reselected
    after seeing a score."""
    groups = build_groups(frame([None] * 120, [f"PDS{i // 3:04d}" for i in range(120)]))
    first = grouped_split(groups, seed=0)[1]
    second = grouped_split(groups, seed=0)[1]
    assert list(first) == list(second)


def test_a_different_seed_gives_a_different_split():
    groups = build_groups(frame([None] * 300, [f"PDS{i // 3:04d}" for i in range(300)]))
    assert list(grouped_split(groups, seed=0)[1]) != list(grouped_split(groups, seed=1)[1])


def test_isolates_without_a_snp_cluster_become_their_own_lineage():
    """610 isolates have no SNP cluster. Treating them as one shared group
    would wrongly force them all onto the same side of the split."""
    groups = build_groups(frame([None] * 6))
    assert groups.nunique() == 6


@pytest.mark.parametrize("test_size", [0.1, 0.2, 0.3])
def test_split_size_is_roughly_as_asked(test_size):
    """Only roughly: whole lineages move together, so the boundary lands
    wherever a group ends."""
    groups = build_groups(frame([None] * 500, [f"PDS{i // 2:04d}" for i in range(500)]))
    _, test = grouped_split(groups, test_size=test_size, seed=0)
    assert abs(len(test) / 500 - test_size) < 0.05
