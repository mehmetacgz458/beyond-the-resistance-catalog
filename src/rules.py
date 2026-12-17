"""Rule-based baselines built from known resistance genes."""

# Carbapenemases that confer meropenem resistance.
# blaOXA-1/-2/-9/-10 are narrow-spectrum oxacillinases and are deliberately excluded.
CARBAPENEMASES = [
    "blaKPC-2", "blaKPC-3",
    "blaNDM-1", "blaNDM-5", "blaNDM-7",
    "blaOXA-48", "blaOXA-181", "blaOXA-232",
]

# Quinolone resistance determining region: gyrA and parC point mutations.
QRDR_PREFIXES = ("gyrA_", "parC_")

# Plasmid-mediated quinolone resistance genes.
PMQR_PREFIXES = ("qnr", "aac(6')-Ib-cr")


def find_qrdr_genes(gene_names) -> list[str]:
    """Select gyrA/parC point mutation names from a collection of gene names."""
    return sorted(g for g in gene_names if g.startswith(QRDR_PREFIXES))


def find_pmqr_genes(gene_names) -> list[str]:
    """Select PMQR gene names from a collection of gene names."""
    return sorted(g for g in gene_names if g.startswith(PMQR_PREFIXES))


def meropenem_rule(X):
    """Predict resistance if any carbapenemase gene is present."""
    present = [g for g in CARBAPENEMASES if g in X.columns]
    return (X[present].sum(axis=1) > 0).astype(int)


def ciprofloxacin_rule(X):
    """Refined rule: 2+ QRDR mutations, or any PMQR gene."""
    qrdr = find_qrdr_genes(X.columns)
    pmqr = find_pmqr_genes(X.columns)
    return ((X[qrdr].sum(axis=1) >= 2) | (X[pmqr].sum(axis=1) > 0)).astype(int)


def explain_meropenem(gene_set) -> tuple[str, str]:
    """Return (call, reason) for a single isolate."""
    found = [g for g in CARBAPENEMASES if g in gene_set]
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