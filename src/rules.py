"""Rule-based baselines built from known resistance genes."""

import re

# Carbapenemase families. The rule matches a family plus an allele number
# rather than a fixed list of alleles: which alleles happen to be frequent is
# a property of one dataset, not of the biology. blaKPC-4 hydrolyses
# carbapenems exactly as blaKPC-2 does, and a rule that only knows the common
# alleles reports a gene as absent when it is present.
CARBAPENEMASE_FAMILIES = ("blaKPC", "blaNDM", "blaIMP", "blaVIM")

_FAMILY_ALLELE = re.compile(
    r"^(?:%s)-\d+[a-z]?$" % "|".join(CARBAPENEMASE_FAMILIES))

# Class D is split. Only the OXA-48-like branch hydrolyses carbapenems;
# blaOXA-1/-2/-9/-10 are narrow-spectrum oxacillinases and are excluded
# despite sharing the prefix. The family is listed explicitly because no
# pattern separates the two branches.
OXA_CARBAPENEMASES = frozenset({
    "blaOXA-48", "blaOXA-162", "blaOXA-181", "blaOXA-204",
    "blaOXA-232", "blaOXA-244", "blaOXA-245", "blaOXA-484", "blaOXA-519",
})

# Quinolone resistance determining region: gyrA and parC point mutations.
QRDR_PREFIXES = ("gyrA_", "parC_")

# Plasmid-mediated quinolone resistance genes.
PMQR_PREFIXES = ("qnr", "aac(6')-Ib-cr")


def is_carbapenemase(gene_name: str) -> bool:
    """True for a carbapenem-hydrolysing beta-lactamase allele.

    An unresolved family call such as a bare `blaKPC` is rejected. Without an
    allele number the detection cannot be confirmed, which is the same
    decision made for a bare `blaOXA` and for PARTIAL gene calls.
    """
    gene_name = gene_name.strip()
    return bool(_FAMILY_ALLELE.match(gene_name)) or gene_name in OXA_CARBAPENEMASES


def find_carbapenemases(gene_names) -> list[str]:
    """Select carbapenemase gene names from a collection of gene names."""
    return sorted(g for g in gene_names if is_carbapenemase(g))


def find_qrdr_genes(gene_names) -> list[str]:
    """Select gyrA/parC point mutation names from a collection of gene names."""
    return sorted(g for g in gene_names if g.startswith(QRDR_PREFIXES))


def find_pmqr_genes(gene_names) -> list[str]:
    """Select PMQR gene names from a collection of gene names."""
    return sorted(g for g in gene_names if g.startswith(PMQR_PREFIXES))


def meropenem_rule(X):
    """Predict resistance if any carbapenemase gene is present."""
    present = find_carbapenemases(X.columns)
    if not present:
        return (X.iloc[:, 0] * 0).astype(int)
    return (X[present].sum(axis=1) > 0).astype(int)


def ciprofloxacin_rule(X):
    """Refined rule: 2+ QRDR mutations, or any PMQR gene."""
    qrdr = find_qrdr_genes(X.columns)
    pmqr = find_pmqr_genes(X.columns)
    return ((X[qrdr].sum(axis=1) >= 2) | (X[pmqr].sum(axis=1) > 0)).astype(int)


def explain_meropenem(gene_set) -> tuple[str, str]:
    """Return (call, reason) for a single isolate."""
    found = find_carbapenemases(gene_set)
    if found:
        return "R", f"carbapenemase present: {', '.join(found)}"
    return "S", "no known carbapenemase gene found"


def explain_ciprofloxacin(gene_set) -> tuple[str, str]:
    """Return (call, reason) for a single isolate."""
    qrdr = find_qrdr_genes(gene_set)
    pmqr = find_pmqr_genes(gene_set)
    if len(qrdr) >= 2:
        return "R", f"{len(qrdr)} QRDR mutations present: {', '.join(qrdr)}"
    if pmqr:
        return "R", f"PMQR gene present: {', '.join(pmqr)}"
    if len(qrdr) == 1:
        return "S", (f"only one QRDR mutation ({qrdr[0]}); "
                     "a single mutation usually stays below the clinical breakpoint")
    return "S", "no QRDR mutation and no PMQR gene found"


# Used by predict.py to loop over antibiotics.
RULES = {
    "meropenem": (meropenem_rule, explain_meropenem),
    "ciprofloxacin": (ciprofloxacin_rule, explain_ciprofloxacin),
}


def rule_predictions(gene_sets, drug: str) -> list[int]:
    """Apply a rule to raw gene sets instead of to the model's feature matrix.

    The feature matrix keeps only genes seen in at least ten isolates, which is
    a modelling decision taken to limit noise. A rule is a biology lookup, not a
    model, and restricting it to that feature space hides rare carbapenemases
    such as blaKPC-4 and reports them as absent. Evaluating through the same
    explain_* function the application calls keeps the two paths identical.
    """
    _, explain = RULES[drug]
    return [1 if explain(set(genes))[0] == "R" else 0 for genes in gene_sets]
