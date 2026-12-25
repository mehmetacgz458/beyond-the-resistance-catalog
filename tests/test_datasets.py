"""Tests for the dataset registry and the lineage-grouped split."""

import csv

import pandas as pd
import pytest

from src.data import build_groups, grouped_split
from src.datasets import DATASETS, raw_path, select_rows


def frame(clusters):
    n = len(clusters)
    return pd.DataFrame({"BioSample": [f"SAMN{i:08d}" for i in range(n)],
                         "SNP cluster": clusters})


def biosamples(name):
    path = raw_path(name)
    if not path.exists():
        pytest.skip(f"{path.name} is not present (data/ is not in the repo)")
    with open(path, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return {row["BioSample"].strip() for row in reader if row.get("BioSample")}


# --- the registry ---------------------------------------------------------

def test_every_dataset_declares_a_label_and_a_note():
    for name, spec in DATASETS.items():
        assert spec["label"], name
        assert spec["note"], name
        assert spec["raw"].endswith(".tsv"), name


def test_select_rows_passes_everything_through_when_no_filter_is_set():
    df = frame([None, "PDS0001.1", "PDS0001.1"])
    for name in DATASETS:
        if DATASETS[name]["select"] is None:
            assert len(select_rows(name, df)) == len(df)


# --- the invariant the two datasets rest on -------------------------------

def test_the_datasets_share_no_isolate():
    """The whole comparison depends on this. An isolate in both would sit in
    one dataset's training set and the other's held-out set, so a model would
    be scored on an isolate it had already seen under another dataset's name.
    The EBI table is built with an anti-join against the NCBI BioSamples; this
    checks the result rather than trusting the build script.
    """
    seen, overlaps = {}, {}
    for name in DATASETS:
        ids = biosamples(name)
        for other, other_ids in seen.items():
            shared = ids & other_ids
            if shared:
                overlaps[f"{other}/{name}"] = sorted(shared)[:5]
        seen[name] = ids
    assert not overlaps, f"isolates in more than one dataset: {overlaps}"


def test_every_dataset_carries_the_four_antibiotics():
    from src.rules import ANTIBIOTICS
    for name in DATASETS:
        path = raw_path(name)
        if not path.exists():
            pytest.skip(f"{path.name} is not present")
        with open(path, encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        labelled = {drug: 0 for drug in ANTIBIOTICS}
        for row in rows:
            for pair in row["AST phenotypes"].split(","):
                if "=" in pair:
                    drug, call = pair.rsplit("=", 1)
                    if drug in labelled and call.strip() in ("R", "S"):
                        labelled[drug] += 1
        thin = {d: n for d, n in labelled.items() if n < 200}
        assert not thin, f"{name} has too few labels for {thin}"


# --- lineage-grouped split ------------------------------------------------

def test_split_never_puts_a_lineage_on_both_sides():
    """The whole point of the split. A random split would put near-identical
    isolates in train and test, and the held-out score would measure
    memorisation."""
    groups = build_groups(frame([f"PDS{i // 4:04d}" for i in range(200)]))
    train, test = grouped_split(groups, test_size=0.2, seed=0)
    assert set(groups.loc[train]) & set(groups.loc[test]) == set()


def test_split_covers_every_isolate_exactly_once():
    groups = build_groups(frame([f"PDS{i // 3:04d}" for i in range(120)]))
    train, test = grouped_split(groups, test_size=0.2, seed=0)
    assert len(train) + len(test) == len(groups)
    assert set(train) | set(test) == set(groups.index)


def test_split_is_reproducible_for_a_seed():
    """The seed is fixed in advance so the held-out set cannot be reselected
    after seeing a score."""
    groups = build_groups(frame([f"PDS{i // 3:04d}" for i in range(120)]))
    assert list(grouped_split(groups, seed=0)[1]) == list(grouped_split(groups, seed=0)[1])


def test_a_different_seed_gives_a_different_split():
    groups = build_groups(frame([f"PDS{i // 3:04d}" for i in range(300)]))
    assert list(grouped_split(groups, seed=0)[1]) != list(grouped_split(groups, seed=1)[1])


def test_isolates_without_a_snp_cluster_become_their_own_lineage():
    """Treating them as one shared group would force unrelated isolates onto
    the same side of every split."""
    assert build_groups(frame([None] * 6)).nunique() == 6


@pytest.mark.parametrize("test_size", [0.1, 0.2, 0.3])
def test_split_size_is_roughly_as_asked(test_size):
    """Only roughly: whole lineages move together, so the boundary lands
    wherever a group ends."""
    groups = build_groups(frame([f"PDS{i // 2:04d}" for i in range(500)]))
    _, test = grouped_split(groups, test_size=test_size, seed=0)
    assert abs(len(test) / 500 - test_size) < 0.05
