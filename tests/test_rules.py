"""Tests for the rule-based baselines.

Two things are being guarded here. First, that each refined rule encodes the
mechanism rather than a prefix: the point of the project is that prefix
matching looks like biology and is not. Second, that the naive rules stay
plausible — a naive baseline nobody would actually propose would inflate every
gap this project reports, which is the methodological error the project exists
to criticise.
"""

import pytest

from src.rules import (
    ANTIBIOTICS,
    NAIVE_RULES,
    RULES,
    causal_genes_for,
    find_aminoglycoside_genes,
    find_carbapenemase_prefixed,
    find_carbapenemases,
    find_gentamicin_genes,
    find_pmqr_genes,
    find_qrdr_genes,
    find_sulfonamide_genes,
    find_trimethoprim_genes,
    is_carbapenemase,
    rule_predictions,
)

MEROPENEM = "meropenem"
CIPROFLOXACIN = "ciprofloxacin"
GENTAMICIN = "gentamicin"
TMP_SMX = "trimethoprim-sulfamethoxazole"


def call(drug, genes, naive=False):
    """The call letter a rule returns for one isolate."""
    return (NAIVE_RULES if naive else RULES)[drug](set(genes))[0]


def reason(drug, genes, naive=False):
    return (NAIVE_RULES if naive else RULES)[drug](set(genes))[1]


# --- Carbapenemase recognition -------------------------------------------

def test_is_carbapenemase_accepts_a_common_allele():
    assert is_carbapenemase("blaKPC-2")


def test_is_carbapenemase_accepts_an_uncommon_allele():
    """blaKPC-4 appears in five isolates and hydrolyses carbapenems exactly as
    blaKPC-2 does. An earlier version of this rule carried a hand-written list
    of frequent alleles and called these isolates susceptible."""
    assert is_carbapenemase("blaKPC-4")
    assert is_carbapenemase("blaNDM-7")
    assert is_carbapenemase("blaVIM-27")


def test_is_carbapenemase_rejects_an_unresolved_family_call():
    """A bare family name means the allele could not be resolved, the same
    situation as a PARTIAL call, so it is not counted as a detection."""
    assert not is_carbapenemase("blaKPC")
    assert not is_carbapenemase("blaOXA")


def test_is_carbapenemase_rejects_narrow_spectrum_oxacillinases():
    """Class D is split: blaOXA-1/-2/-9/-10 share the prefix with blaOXA-48 but
    do not hydrolyse carbapenems. This is the single discrimination the refined
    meropenem rule is built on."""
    for gene in ("blaOXA-1", "blaOXA-2", "blaOXA-9", "blaOXA-10"):
        assert not is_carbapenemase(gene), gene


def test_is_carbapenemase_accepts_the_oxa_48_like_branch():
    for gene in ("blaOXA-48", "blaOXA-181", "blaOXA-232", "blaOXA-244"):
        assert is_carbapenemase(gene), gene


def test_find_carbapenemases_covers_every_ambler_class():
    genes = {"blaKPC-2", "blaNDM-1", "blaIMP-4", "blaVIM-1", "blaOXA-48",
             "blaSHV-11", "blaOXA-1", "fosA"}
    assert find_carbapenemases(genes) == [
        "blaIMP-4", "blaKPC-2", "blaNDM-1", "blaOXA-48", "blaVIM-1"]


# --- Meropenem ------------------------------------------------------------

def test_meropenem_is_resistant_with_a_carbapenemase():
    assert call(MEROPENEM, {"blaKPC-2", "blaSHV-11"}) == "R"


def test_meropenem_is_susceptible_with_only_narrow_spectrum_beta_lactamases():
    assert call(MEROPENEM, {"blaOXA-1", "blaSHV-11", "blaTEM-1"}) == "S"


def test_meropenem_reason_names_the_gene_it_found():
    assert "blaNDM-1" in reason(MEROPENEM, {"blaNDM-1"})


# --- Ciprofloxacin --------------------------------------------------------

def test_ciprofloxacin_is_resistant_with_two_qrdr_mutations():
    assert call(CIPROFLOXACIN, {"gyrA_S83I", "parC_S80I"}) == "R"


def test_ciprofloxacin_is_susceptible_with_one_qrdr_mutation():
    """A single QRDR mutation usually raises the MIC without crossing the
    clinical breakpoint; resistance is built stepwise."""
    assert call(CIPROFLOXACIN, {"gyrA_S83F"}) == "S"


def test_ciprofloxacin_is_resistant_with_a_pmqr_gene_alone():
    assert call(CIPROFLOXACIN, {"qnrS1"}) == "R"


def test_ciprofloxacin_separates_the_cr_variant_from_plain_aac_6_ib():
    """aac(6')-Ib-cr acquired two substitutions that let it acetylate
    ciprofloxacin; plain aac(6')-Ib cannot and is not a PMQR gene."""
    assert find_pmqr_genes({"aac(6')-Ib-cr5"}) == ["aac(6')-Ib-cr5"]
    assert find_pmqr_genes({"aac(6')-Ib"}) == []
    assert call(CIPROFLOXACIN, {"aac(6')-Ib"}) == "S"


def test_ciprofloxacin_is_susceptible_with_no_mechanism():
    assert call(CIPROFLOXACIN, {"blaKPC-2", "sul1"}) == "S"


# --- Gentamicin -----------------------------------------------------------

def test_gentamicin_is_resistant_with_an_aac_3_enzyme():
    assert call(GENTAMICIN, {"aac(3)-IIe"}) == "R"
    assert call(GENTAMICIN, {"aac(3)-IId"}) == "R"


def test_gentamicin_is_resistant_with_ant_2_prime_prime():
    assert call(GENTAMICIN, {"ant(2'')-Ia"}) == "R"


def test_gentamicin_is_resistant_with_a_16s_methyltransferase():
    """These modify the ribosomal target itself and defeat every clinically
    used aminoglycoside, so they do not need a gentamicin-specific enzyme."""
    for gene in ("armA", "rmtB1", "rmtF1", "npmA"):
        assert call(GENTAMICIN, {gene}) == "R", gene


def test_gentamicin_is_susceptible_with_other_aminoglycoside_enzymes():
    """The discrimination that carries the gentamicin rule. These enzymes act
    on amikacin, tobramycin, kanamycin or streptomycin, not on gentamicin.
    Counting them resistant produced 412 false alarms against 24."""
    others = {"aac(6')-Ib", "aph(3')-Ia", "aph(3'')-Ib", "aph(6)-Id",
              "aadA1", "aadA2"}
    assert find_gentamicin_genes(others) == []
    assert call(GENTAMICIN, others) == "S"


def test_gentamicin_reason_explains_why_other_genes_were_not_counted():
    text = reason(GENTAMICIN, {"aac(6')-Ib", "aadA1"})
    assert "none of which acts on gentamicin" in text


def test_gentamicin_is_susceptible_with_no_aminoglycoside_gene():
    assert call(GENTAMICIN, {"blaKPC-2", "gyrA_S83I"}) == "S"


# --- Trimethoprim-sulfamethoxazole ---------------------------------------

def test_tmp_smx_needs_both_halves_defeated():
    """A synergistic combination: defeating one enzyme leaves the other drug
    working. Requiring both scored 0.918 against 0.827 for either alone."""
    assert call(TMP_SMX, {"dfrA12", "sul1"}) == "R"


def test_tmp_smx_is_susceptible_with_trimethoprim_resistance_only():
    assert call(TMP_SMX, {"dfrA12"}) == "S"
    assert "sulfamethoxazole still active" in reason(TMP_SMX, {"dfrA12"})


def test_tmp_smx_is_susceptible_with_sulfonamide_resistance_only():
    assert call(TMP_SMX, {"sul1"}) == "S"
    assert "trimethoprim still active" in reason(TMP_SMX, {"sul1"})


def test_tmp_smx_gene_families_are_selected_separately():
    genes = {"dfrA12", "dfrA14", "sul1", "sul2", "blaKPC-2"}
    assert find_trimethoprim_genes(genes) == ["dfrA12", "dfrA14"]
    assert find_sulfonamide_genes(genes) == ["sul1", "sul2"]


# --- Naive rules ----------------------------------------------------------

def test_naive_meropenem_makes_the_prefix_mistake():
    """The naive rule counts anything with a carbapenemase-family prefix,
    including the narrow-spectrum oxacillinases. This is the error the refined
    rule corrects, and the gap between them is what the project measures."""
    assert call(MEROPENEM, {"blaOXA-1"}, naive=True) == "R"
    assert call(MEROPENEM, {"blaOXA-1"}) == "S"


def test_naive_meropenem_is_not_a_strawman():
    """It must not be 'any beta-lactamase'. Nearly every K. pneumoniae carries
    intrinsic blaSHV, so that rule calls almost the whole dataset resistant
    (balanced accuracy 0.542) and would inflate the reported gap threefold."""
    assert call(MEROPENEM, {"blaSHV-11", "blaTEM-1"}, naive=True) == "S"
    assert find_carbapenemase_prefixed({"blaSHV-11", "blaTEM-1"}) == []


def test_naive_ciprofloxacin_accepts_a_single_qrdr_mutation():
    assert call(CIPROFLOXACIN, {"gyrA_S83F"}, naive=True) == "R"
    assert call(CIPROFLOXACIN, {"gyrA_S83F"}) == "S"


def test_naive_gentamicin_counts_every_aminoglycoside_gene():
    assert call(GENTAMICIN, {"aac(6')-Ib"}, naive=True) == "R"
    assert call(GENTAMICIN, {"aac(6')-Ib"}) == "S"


def test_naive_tmp_smx_accepts_either_half():
    assert call(TMP_SMX, {"sul1"}, naive=True) == "R"
    assert call(TMP_SMX, {"dfrA12"}, naive=True) == "R"


def test_find_aminoglycoside_genes_is_wider_than_the_gentamicin_set():
    genes = {"aac(3)-IIe", "aac(6')-Ib", "aph(3')-Ia", "aadA1", "armA"}
    assert set(find_gentamicin_genes(genes)) == {"aac(3)-IIe", "armA"}
    assert len(find_aminoglycoside_genes(genes)) == 5


# --- Causal feature sets --------------------------------------------------

def test_causal_genes_match_the_refined_rule_for_every_drug():
    """The model's causal feature set and the refined rule must encode the same
    biology. If they drift apart the model disagrees with its own baseline
    about what counts as a mechanism, and RQ3 stops meaning anything."""
    genes = ["blaKPC-2", "blaOXA-1", "gyrA_S83I", "parC_S80I", "qnrS1",
             "aac(3)-IIe", "aac(6')-Ib", "armA", "sul1", "dfrA12", "fosA"]
    assert causal_genes_for(MEROPENEM, genes) == find_carbapenemases(genes)
    assert set(causal_genes_for(CIPROFLOXACIN, genes)) == set(
        find_qrdr_genes(genes) + find_pmqr_genes(genes))
    assert causal_genes_for(GENTAMICIN, genes) == find_gentamicin_genes(genes)
    assert set(causal_genes_for(TMP_SMX, genes)) == set(
        find_trimethoprim_genes(genes) + find_sulfonamide_genes(genes))


def test_causal_genes_rejects_an_unregistered_drug():
    with pytest.raises(ValueError, match="No causal gene set"):
        causal_genes_for("amikacin", ["aac(6')-Ib"])


# --- Batch evaluation -----------------------------------------------------

def test_rule_predictions_sees_genes_absent_from_the_feature_matrix():
    """Rules read raw gene sets, not the model's feature matrix. The matrix
    keeps only genes seen in ten or more isolates, which would hide blaKPC-4
    and report a carbapenemase carrier as susceptible."""
    assert rule_predictions([{"blaKPC-4"}, {"blaSHV-11"}], MEROPENEM) == [1, 0]


def test_rule_predictions_matches_the_explanation_path():
    """Scoring and the interface must not be able to disagree: both go through
    the same explain_* function."""
    sets = [{"gyrA_S83I", "parC_S80I"}, {"gyrA_S83F"}, {"qnrB1"}, set()]
    assert rule_predictions(sets, CIPROFLOXACIN) == [
        1 if call(CIPROFLOXACIN, s) == "R" else 0 for s in sets]


def test_rule_predictions_can_run_the_naive_variant():
    sets = [{"blaOXA-1"}, {"blaKPC-2"}]
    assert rule_predictions(sets, MEROPENEM, naive=True) == [1, 1]
    assert rule_predictions(sets, MEROPENEM) == [0, 1]


def test_every_antibiotic_has_both_a_refined_and_a_naive_rule():
    assert set(RULES) == set(ANTIBIOTICS)
    assert set(NAIVE_RULES) == set(ANTIBIOTICS)
