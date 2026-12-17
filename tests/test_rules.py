"""Tests for the rule-based baselines.

These encode the biology the rules are meant to express, so a change that
breaks the biology fails here rather than silently shifting the results.
"""

import pandas as pd

from src.rules import (ciprofloxacin_rule, explain_ciprofloxacin,
                       explain_meropenem, find_pmqr_genes, find_qrdr_genes,
                       meropenem_rule)


def frame(rows, columns):
    index = [f"S{i}" for i in range(len(rows))]
    return pd.DataFrame(rows, columns=columns, index=index)


# --- meropenem ------------------------------------------------------------

def test_meropenem_rule_flags_an_isolate_with_a_carbapenemase():
    X = frame([[1, 0], [0, 0]], ["blaKPC-2", "blaTEM-1"])
    assert meropenem_rule(X).tolist() == [1, 0]


def test_meropenem_rule_ignores_narrow_spectrum_oxacillinases():
    """blaOXA-1 shares the prefix of blaOXA-48 but is not a carbapenemase."""
    X = frame([[1, 0]], ["blaOXA-1", "blaKPC-2"])
    assert meropenem_rule(X).tolist() == [0]


def test_meropenem_rule_accepts_any_carbapenemase_family():
    X = frame([[1], [0]], ["blaNDM-1"])
    assert meropenem_rule(X).tolist() == [1, 0]


def test_explain_meropenem_names_the_gene_it_found():
    call, reason = explain_meropenem({"blaKPC-2", "fosA"})
    assert call == "R"
    assert "blaKPC-2" in reason


def test_explain_meropenem_is_susceptible_without_a_carbapenemase():
    call, _ = explain_meropenem({"blaOXA-1", "fosA", "oqxA"})
    assert call == "S"


# --- ciprofloxacin --------------------------------------------------------

def test_ciprofloxacin_rule_encodes_the_two_mutation_threshold():
    """One QRDR mutation is not enough; two are. PMQR alone also counts."""
    columns = ["gyrA_S83I", "parC_S80I", "qnrS1"]
    X = frame([[1, 0, 0],
               [1, 1, 0],
               [0, 0, 1],
               [0, 0, 0]], columns)
    assert ciprofloxacin_rule(X).tolist() == [0, 1, 1, 0]


def test_explain_ciprofloxacin_says_why_one_mutation_is_not_enough():
    call, reason = explain_ciprofloxacin({"gyrA_S83I"})
    assert call == "S"
    assert "one QRDR mutation" in reason


def test_explain_ciprofloxacin_reports_the_mutation_count():
    call, reason = explain_ciprofloxacin({"gyrA_S83I", "parC_S80I"})
    assert call == "R"
    assert "2 QRDR" in reason


def test_explain_ciprofloxacin_falls_back_to_pmqr():
    call, reason = explain_ciprofloxacin({"qnrS1"})
    assert call == "R"
    assert "PMQR" in reason


# --- gene selection helpers ----------------------------------------------

def test_find_qrdr_genes_excludes_intrinsic_efflux_pumps():
    """oqxA/oqxB are present in nearly every K. pneumoniae isolate."""
    names = ["gyrA_S83I", "parC_S80I", "oqxA", "oqxB19", "qnrS1"]
    assert find_qrdr_genes(names) == ["gyrA_S83I", "parC_S80I"]


def test_find_pmqr_genes_excludes_the_plain_aminoglycoside_enzyme():
    """aac(6')-Ib affects aminoglycosides; only the -cr variant hits quinolones."""
    names = ["aac(6')-Ib", "aac(6')-Ib-cr5", "qnrB1", "sul1"]
    assert find_pmqr_genes(names) == ["aac(6')-Ib-cr5", "qnrB1"]