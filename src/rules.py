"""Rule-based baselines built from known resistance genes.

Each antibiotic carries two rules. The naive rule is what a first reading of
the gene catalogue suggests; the refined rule is what the biology actually
supports. The gap between them is the measurement this project exists to
make, so both are kept and both are reported.
"""

import re

# --- Carbapenems (meropenem) ---------------------------------------------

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

# --- Fluoroquinolones (ciprofloxacin) ------------------------------------

# Quinolone resistance determining region: gyrA and parC point mutations.
QRDR_PREFIXES = ("gyrA_", "parC_")

# Plasmid-mediated quinolone resistance genes.
PMQR_PREFIXES = ("qnr", "aac(6')-Ib-cr")

# --- Aminoglycosides (gentamicin) ----------------------------------------

# Gentamicin is inactivated by the AAC(3) acetyltransferase family and by
# ANT(2'')-Ia. The other enzyme families share the naming convention but act
# on different members of the class: AAC(6') on amikacin, tobramycin and
# kanamycin; APH(3') on kanamycin; APH(3'')/APH(6) on streptomycin; AadA on
# streptomycin and spectinomycin. A rule that counts any aminoglycoside gene
# therefore raises hundreds of false alarms.
GENTAMICIN_AME_PREFIXES = ("aac(3)-", "ant(2'')-")

# 16S rRNA methyltransferases modify the ribosomal target itself and defeat
# every clinically used aminoglycoside, gentamicin included.
AMINOGLYCOSIDE_METHYLASES = ("armA", "rmt", "npmA")

# What the naive rule matches: any aminoglycoside-modifying enzyme.
ANY_AMINOGLYCOSIDE_PREFIXES = ("aac(", "aph(", "ant(", "aadA", "aadB",
                               "armA", "rmt", "npmA")

# --- Folate pathway (trimethoprim-sulfamethoxazole) ----------------------

# A synergistic combination: trimethoprim blocks dihydrofolate reductase,
# sulfamethoxazole blocks dihydropteroate synthase. Defeating one half leaves
# the other working, so clinical resistance to the combination generally
# requires both. The naive rule accepts either half.
TRIMETHOPRIM_PREFIXES = ("dfr",)
SULFONAMIDE_PREFIXES = ("sul",)

# The naive meropenem rule. The plausible mistake is not "any beta-lactamase"
# — nobody proposes that, and in K. pneumoniae the intrinsic blaSHV would make
# it call almost every isolate resistant. The mistake people actually make is
# going by prefix: blaOXA-48 is a carbapenemase, so blaOXA-1 is counted as one
# too. Measuring against a strawman would inflate the gap this project reports,
# which is the error the project exists to criticise.
_CARBAPENEMASE_PREFIX = re.compile(r"^bla(?:KPC|NDM|IMP|VIM|OXA)")


# --- Gene selection -------------------------------------------------------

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


def find_carbapenemase_prefixed(gene_names) -> list[str]:
    """Select anything whose prefix suggests a carbapenemase. Naive rule only.

    Includes the narrow-spectrum oxacillinases that the refined rule excludes.
    """
    return sorted(g for g in gene_names if _CARBAPENEMASE_PREFIX.match(g))


def find_qrdr_genes(gene_names) -> list[str]:
    """Select gyrA/parC point mutation names from a collection of gene names."""
    return sorted(g for g in gene_names if g.startswith(QRDR_PREFIXES))


def find_pmqr_genes(gene_names) -> list[str]:
    """Select PMQR gene names from a collection of gene names."""
    return sorted(g for g in gene_names if g.startswith(PMQR_PREFIXES))


def find_gentamicin_genes(gene_names) -> list[str]:
    """Select genes that act on gentamicin specifically."""
    return sorted(g for g in gene_names
                  if g.startswith(GENTAMICIN_AME_PREFIXES)
                  or g.startswith(AMINOGLYCOSIDE_METHYLASES))


def find_aminoglycoside_genes(gene_names) -> list[str]:
    """Select every aminoglycoside-modifying enzyme. Naive rule only."""
    return sorted(g for g in gene_names
                  if g.startswith(ANY_AMINOGLYCOSIDE_PREFIXES))


def find_trimethoprim_genes(gene_names) -> list[str]:
    """Select trimethoprim-resistant dihydrofolate reductase genes."""
    return sorted(g for g in gene_names if g.startswith(TRIMETHOPRIM_PREFIXES))


def find_sulfonamide_genes(gene_names) -> list[str]:
    """Select sulfonamide-resistant dihydropteroate synthase genes."""
    return sorted(g for g in gene_names if g.startswith(SULFONAMIDE_PREFIXES))


# --- Refined rules: (call, reason) for one isolate ------------------------

def explain_meropenem(gene_set) -> tuple[str, str]:
    found = find_carbapenemases(gene_set)
    if found:
        return "R", f"carbapenemase present: {', '.join(found)}"
    return "S", "no known carbapenemase gene found"


def explain_ciprofloxacin(gene_set) -> tuple[str, str]:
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


def explain_gentamicin(gene_set) -> tuple[str, str]:
    found = find_gentamicin_genes(gene_set)
    if found:
        return "R", f"gentamicin-active enzyme present: {', '.join(found)}"
    others = find_aminoglycoside_genes(gene_set)
    if others:
        return "S", (f"{len(others)} aminoglycoside gene(s) present "
                     f"({', '.join(others[:3])}), none of which acts on gentamicin")
    return "S", "no aminoglycoside-modifying enzyme found"


def explain_trimethoprim_sulfamethoxazole(gene_set) -> tuple[str, str]:
    dfr = find_trimethoprim_genes(gene_set)
    sul = find_sulfonamide_genes(gene_set)
    if dfr and sul:
        return "R", (f"both halves defeated: {', '.join(dfr)} (trimethoprim) "
                     f"and {', '.join(sul)} (sulfamethoxazole)")
    if dfr:
        return "S", (f"trimethoprim resistance only ({', '.join(dfr)}); "
                     "sulfamethoxazole still active")
    if sul:
        return "S", (f"sulfamethoxazole resistance only ({', '.join(sul)}); "
                     "trimethoprim still active")
    return "S", "no dfr or sul gene found"


# --- Naive rules: the first reading of the catalogue ----------------------

def explain_naive_meropenem(gene_set) -> tuple[str, str]:
    found = find_carbapenemase_prefixed(gene_set)
    if found:
        return "R", f"carbapenemase-family prefix present: {', '.join(found[:3])}"
    return "S", "no carbapenemase-family prefix found"


def explain_naive_ciprofloxacin(gene_set) -> tuple[str, str]:
    qrdr = find_qrdr_genes(gene_set)
    if qrdr:
        return "R", f"QRDR mutation present: {', '.join(qrdr)}"
    return "S", "no QRDR mutation found"


def explain_naive_gentamicin(gene_set) -> tuple[str, str]:
    found = find_aminoglycoside_genes(gene_set)
    if found:
        return "R", f"aminoglycoside gene present: {', '.join(found[:3])}"
    return "S", "no aminoglycoside gene found"


def explain_naive_trimethoprim_sulfamethoxazole(gene_set) -> tuple[str, str]:
    found = find_trimethoprim_genes(gene_set) + find_sulfonamide_genes(gene_set)
    if found:
        return "R", f"folate pathway gene present: {', '.join(found[:3])}"
    return "S", "no dfr or sul gene found"


# --- Registries -----------------------------------------------------------

ANTIBIOTICS = ["meropenem", "ciprofloxacin", "gentamicin",
               "trimethoprim-sulfamethoxazole"]

# Short labels for tables and the interface.
DISPLAY_NAMES = {
    "meropenem": "Meropenem",
    "ciprofloxacin": "Ciprofloxacin",
    "gentamicin": "Gentamicin",
    "trimethoprim-sulfamethoxazole": "Trimethoprim-sulfamethoxazole",
}

RULES = {
    "meropenem": explain_meropenem,
    "ciprofloxacin": explain_ciprofloxacin,
    "gentamicin": explain_gentamicin,
    "trimethoprim-sulfamethoxazole": explain_trimethoprim_sulfamethoxazole,
}

NAIVE_RULES = {
    "meropenem": explain_naive_meropenem,
    "ciprofloxacin": explain_naive_ciprofloxacin,
    "gentamicin": explain_naive_gentamicin,
    "trimethoprim-sulfamethoxazole": explain_naive_trimethoprim_sulfamethoxazole,
}


def causal_genes_for(drug: str, gene_names) -> list[str]:
    """Genes with a known mechanism against this drug.

    The same biology the refined rule encodes, expressed as a feature set.
    RQ3 showed that restricting the model to these genes both improves it and
    removes almost all of the lineage leakage, so the two must stay in step:
    changing a rule without changing this function would leave the model
    disagreeing with its own baseline about what counts as causal.
    """
    names = list(gene_names)
    if drug == "meropenem":
        return find_carbapenemases(names)
    if drug == "ciprofloxacin":
        return find_qrdr_genes(names) + find_pmqr_genes(names)
    if drug == "gentamicin":
        return find_gentamicin_genes(names)
    if drug == "trimethoprim-sulfamethoxazole":
        return find_trimethoprim_genes(names) + find_sulfonamide_genes(names)
    raise ValueError(f"No causal gene set defined for {drug!r}")


def rule_predictions(gene_sets, drug: str, naive: bool = False) -> list[int]:
    """Apply a rule to raw gene sets instead of to the model's feature matrix.

    The feature matrix keeps only genes seen in at least ten isolates, which is
    a modelling decision taken to limit noise. A rule is a biology lookup, not a
    model, and restricting it to that feature space hides rare carbapenemases
    such as blaKPC-4 and reports them as absent. Evaluating through the same
    explain_* function the application calls keeps the two paths identical.
    """
    explain = (NAIVE_RULES if naive else RULES)[drug]
    return [1 if explain(set(genes))[0] == "R" else 0 for genes in gene_sets]
