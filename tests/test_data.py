"""Tests for parsing and feature building."""

import pandas as pd
import pytest

from src.data import (build_feature_matrix, build_groups, build_labels,
                      extract_genes, parse_pairs)


@pytest.fixture
def table():
    """Two isolates, enough to exercise every branch."""
    return pd.DataFrame({
        "BioSample": ["S1", "S2"],
        "AMR genotypes": ["blaKPC-2=COMPLETE,gyrA_S83I=POINT",
                          "gyrA_S83I=POINT,qnrS1=COMPLETE"],
        "AST phenotypes": ["meropenem=R,ciprofloxacin=S",
                           "meropenem=I,ciprofloxacin=R"],
        "SNP cluster": ["PDS001", None],
    })


# --- parse_pairs ----------------------------------------------------------

def test_parse_pairs_splits_on_comma_and_equals():
    assert parse_pairs("a=1,b=2") == {"a": "1", "b": "2"}


def test_parse_pairs_keeps_spaces_inside_names():
    """Antibiotic names such as 'polymyxin B' contain a space."""
    assert parse_pairs("polymyxin B=R") == {"polymyxin B": "R"}


def test_parse_pairs_keeps_brackets_and_quotes_in_gene_names():
    assert parse_pairs("aac(6')-Ib=COMPLETE") == {"aac(6')-Ib": "COMPLETE"}


def test_parse_pairs_ignores_fragments_without_a_value():
    assert parse_pairs("a=1,broken,b=2") == {"a": "1", "b": "2"}


def test_parse_pairs_handles_an_empty_cell():
    assert parse_pairs(float("nan")) == {}


# --- extract_genes --------------------------------------------------------

def test_extract_genes_keeps_only_confident_categories():
    cell = "blaKPC-2=COMPLETE,gyrA_S83I=POINT,blaOXA=MISTRANSLATION"
    assert extract_genes(cell) == {"blaKPC-2", "gyrA_S83I"}


def test_extract_genes_returns_gene_names_not_categories():
    """Regression test: an early version returned the category instead.

    That bug raised no error - it silently produced an all-zero feature
    matrix, which is exactly the kind of failure a test has to catch.
    """
    assert extract_genes("blaKPC-2=COMPLETE") == {"blaKPC-2"}


def test_extract_genes_is_empty_when_nothing_is_confident():
    assert extract_genes("blaOXA=MISTRANSLATION,sul1=PARTIAL") == set()


# --- build_feature_matrix -------------------------------------------------

def test_build_feature_matrix_marks_presence_and_absence(table):
    X = build_feature_matrix(table, ["blaKPC-2", "gyrA_S83I", "qnrS1"])
    assert X.loc["S1"].tolist() == [1, 1, 0]
    assert X.loc["S2"].tolist() == [0, 1, 1]


def test_build_feature_matrix_keeps_the_requested_column_order(table):
    """Column order must follow the stored gene list, not the data."""
    genes = ["qnrS1", "blaKPC-2"]
    assert list(build_feature_matrix(table, genes).columns) == genes


def test_build_feature_matrix_still_creates_a_column_for_an_unseen_gene(table):
    """A gene the model was trained on must get a column even if absent.

    Without this, a new isolate would produce a narrower matrix than the
    model expects and the prediction would be meaningless.
    """
    X = build_feature_matrix(table, ["blaNDM-1"])
    assert X["blaNDM-1"].tolist() == [0, 0]


def test_build_feature_matrix_is_indexed_by_biosample(table):
    X = build_feature_matrix(table, ["blaKPC-2"])
    assert list(X.index) == ["S1", "S2"]


# --- build_labels ---------------------------------------------------------

def test_build_labels_maps_resistant_to_one_and_susceptible_to_zero(table):
    y = build_labels(table, ["meropenem", "ciprofloxacin"])
    assert y.loc["S1", "meropenem"] == 1
    assert y.loc["S1", "ciprofloxacin"] == 0
    assert y.loc["S2", "ciprofloxacin"] == 1


def test_build_labels_drops_intermediate_results(table):
    """'I' is neither resistant nor susceptible, so it must not become a label."""
    y = build_labels(table, ["meropenem"])
    assert pd.isna(y.loc["S2", "meropenem"])


def test_build_labels_returns_nan_for_an_untested_antibiotic(table):
    y = build_labels(table, ["colistin"])
    assert y["colistin"].isna().all()


# --- build_groups ---------------------------------------------------------

def test_build_groups_uses_the_snp_cluster_when_there_is_one(table):
    assert build_groups(table).loc["S1"] == "PDS001"


def test_build_groups_gives_a_clusterless_isolate_its_own_group(table):
    """An isolate with no close relative cannot leak, so it is kept."""
    groups = build_groups(table)
    assert groups.loc["S2"] != groups.loc["S1"]
    assert groups.nunique() == 2