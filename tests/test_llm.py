"""Tests for the report faithfulness check.

These guard the measuring instrument rather than the model. Two earlier
versions of this check reported a report as faithful when it was not: one
counted a correctly negated gene as a hallucination, and one failed to find
the sentence discussing a drug because the report used a different name for
it. A check that silently passes is worse than no check.
"""

from src.llm import _drug_pattern, check_faithfulness

RESULT = {
    "genes_found": ["blaKPC-2"],
    "n_genes": 1,
    "confidence": {"level": "medium"},
    "predictions": {
        "meropenem": {
            "model": {"call": "R", "probability": 0.94},
            "rule": {"call": "R", "reason": "carbapenemase present: blaKPC-2"},
            "agreement": True,
            "top_features": [{"gene": "blaKPC-2", "present": 1, "shap": 1.2},
                             {"gene": "blaNDM-1", "present": 0, "shap": -0.3}],
        },
        "trimethoprim-sulfamethoxazole": {
            "model": {"call": "S", "probability": 0.12},
            "rule": {"call": "S", "reason": "no dfr or sul gene found"},
            "agreement": True,
            "top_features": [{"gene": "sul1", "present": 0, "shap": -0.8}],
        },
    },
}
VOCABULARY = ["blaKPC-2", "blaNDM-1", "sul1", "gyrA_S83I"]


def check(text):
    return check_faithfulness(text, RESULT, vocabulary=VOCABULARY)


# --- Drug name matching ---------------------------------------------------

def test_a_drug_is_found_under_any_of_its_names():
    pattern = _drug_pattern("trimethoprim-sulfamethoxazole")
    for name in ("TMP-SMX", "co-trimoxazole", "trimethoprim/sulfamethoxazole",
                 "SXT", "trimethoprim"):
        assert pattern.search(f"The isolate and {name} were considered."), name


def test_a_drug_name_inside_a_longer_word_is_not_a_match():
    assert not _drug_pattern("ciprofloxacin").search("aac(6')-Ib-cr5 was found")


def test_a_hyphenated_compound_still_counts_as_a_mention():
    assert _drug_pattern("meropenem").search("a meropenem-resistant isolate")


# --- Call mismatches ------------------------------------------------------

def test_a_contradicting_call_is_caught_under_an_alias():
    """The regression this alias table exists for: the report contradicts the
    model, but writes the drug as TMP-SMX."""
    report = ("Meropenem is not expected to be effective. "
              "TMP-SMX will be ineffective against this isolate.")
    assert "trimethoprim-sulfamethoxazole" in check(report)["call_mismatches"]


def test_an_agreeing_report_has_no_mismatch():
    report = ("The isolate is resistant to meropenem. "
              "TMP-SMX is expected to be effective.")
    assert check(report)["call_mismatches"] == []


def test_wording_without_the_word_resistant_still_counts():
    """"Will not work" is the same claim as "resistant"."""
    report = "Meropenem is expected to be effective here. TMP-SMX: susceptible."
    assert "meropenem" in check(report)["call_mismatches"]


# --- Omission -------------------------------------------------------------

def test_a_drug_the_report_never_mentions_is_reported():
    """A report that quietly drops an antibiotic used to score as faithful,
    because a missing drug produced an empty window and no error."""
    report = "The isolate is resistant to meropenem."
    assert check(report)["drugs_not_discussed"] == ["trimethoprim-sulfamethoxazole"]


def test_nothing_is_reported_missing_when_both_drugs_are_covered():
    report = ("Meropenem is ineffective. "
              "Trimethoprim-sulfamethoxazole should remain effective.")
    assert check(report)["drugs_not_discussed"] == []


# --- Gene claims ----------------------------------------------------------

def test_a_gene_the_isolate_does_not_carry_is_flagged():
    report = ("Meropenem is ineffective: the isolate carries blaKPC-2 and "
              "gyrA_S83I. TMP-SMX remains effective.")
    assert check(report)["unsupported_genes"] == ["gyrA_S83I"]


def test_an_absent_gene_stated_as_present_is_flagged():
    report = ("Meropenem is ineffective. The isolate carries blaNDM-1. "
              "TMP-SMX remains effective.")
    assert check(report)["absent_genes_stated_as_present"] == ["blaNDM-1"]


def test_an_absent_gene_correctly_negated_is_not_an_error():
    """The distinction a previous version of this check missed: saying a gene
    was not found is accurate reporting, not a hallucination."""
    report = ("Meropenem is ineffective because blaKPC-2 is present. "
              "No blaNDM-1 was detected. TMP-SMX remains effective.")
    result = check(report)
    assert result["absent_genes_stated_as_present"] == []
    assert "blaNDM-1" in result["absent_genes_correctly_negated"]


# --- Negated wording ------------------------------------------------------
#
# The check scored these wrong before: "not expected to be effective" contains
# the word "effective", so it was read as a susceptible call and a report that
# agreed with an R prediction was reported as contradicting it. The error rate
# this inflated is the number RQ4 reports, so the regression is guarded here.

def test_a_negated_effective_is_not_read_as_susceptible():
    report = ("Meropenem is not expected to be effective. "
              "TMP-SMX is expected to be effective.")
    assert check(report)["call_mismatches"] == []


def test_unlikely_to_be_effective_agrees_with_a_resistant_call():
    report = ("Meropenem is unlikely to be effective. "
              "TMP-SMX is expected to be effective.")
    assert check(report)["call_mismatches"] == []


def test_will_not_work_agrees_with_a_resistant_call():
    report = "Meropenem will not work. TMP-SMX is expected to be effective."
    assert check(report)["call_mismatches"] == []


def test_no_longer_effective_agrees_with_a_resistant_call():
    report = ("Meropenem is no longer effective against it. "
              "TMP-SMX is expected to be effective.")
    assert check(report)["call_mismatches"] == []


def test_a_negated_phrase_about_a_susceptible_drug_is_still_caught():
    report = ("Meropenem is ineffective. "
              "TMP-SMX will not be effective either.")
    assert "trimethoprim-sulfamethoxazole" in check(report)["call_mismatches"]


def test_the_noun_susceptibility_states_the_call_too():
    """Caught by hand-auditing the RQ4 sample: a report writing "the model
    predicts susceptibility" was scored as contradicting a susceptible call."""
    report = ("Meropenem is ineffective. The model predicts susceptibility "
              "to TMP-SMX.")
    assert check(report)["call_mismatches"] == []
