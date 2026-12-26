"""Single-isolate prediction: rule, model, SHAP reasoning and confidence."""

import numpy as np
import pandas as pd
import shap

from .data import extract_genes
from .datasets import DEFAULT_DATASET
from .models import ANTIBIOTICS, load_model, load_training_data
from .rules import RULES

SIMILARITY_THRESHOLD = 0.70

# The same report is spelled differently by different NCBI tools: an
# AMRFinderPlus run writes "Element symbol" (older versions "Gene symbol"),
# a MicroBIGG-E web download prefixes the first header with "#", and the
# BigQuery export uses lower-case names with underscores. Columns are matched
# on a normalised form so every spelling loads.
GENE_COLUMNS = ("element symbol", "gene symbol")
METHOD_COLUMNS = ("method", "amrfinder method")
TYPE_COLUMNS = ("type", "element type")
CONFIDENT_METHODS = ("ALLELE", "EXACT", "BLAST", "POINT", "COMPLETE")

_EXPLAINERS: dict = {}


def genes_from_dataset(df: pd.DataFrame, biosample: str) -> set[str]:
    """Gene set of one isolate taken from the NCBI table."""
    row = df.loc[df["BioSample"] == biosample]
    if row.empty:
        raise ValueError(f"BioSample {biosample} not found")
    return extract_genes(row["AMR genotypes"].iloc[0])


def _column(frame: pd.DataFrame, names: tuple[str, ...]):
    """Find a column by meaning rather than by exact spelling."""
    lookup = {str(c).lstrip("#").strip().lower().replace("_", " "): c
              for c in frame.columns}
    return next((lookup[name] for name in names if name in lookup), None)


def genes_from_amrfinder_tsv(path) -> set[str]:
    """Gene set from an AMRFinderPlus report or a MicroBIGG-E download.

    Two filters are applied, each only when the file carries the column.

    Type, because a MicroBIGG-E download also lists stress-response and
    virulence elements. The isolate table this project trained on keeps those
    in separate columns, so counting them here would report copper and
    arsenic genes as antibiotic resistance.

    Method, because a call truncated at a contig edge, or found only by HMM,
    is not evidence that the gene is present and functional.
    """
    df = pd.read_csv(path, sep="\t")
    gene_col = _column(df, GENE_COLUMNS)
    if gene_col is None:
        raise ValueError(f"No gene symbol column found. Columns: {list(df.columns)}")

    type_col = _column(df, TYPE_COLUMNS)
    if type_col is not None:
        df = df[df[type_col].astype(str).str.strip().str.upper() == "AMR"]

    method_col = _column(df, METHOD_COLUMNS)
    if method_col is not None:
        keep = df[method_col].astype(str).str.upper().str.startswith(CONFIDENT_METHODS)
        df = df[keep]

    return set(df[gene_col].astype(str).str.strip())


def _feature_vector(gene_set: set[str], features: list[str]) -> pd.DataFrame:
    """One-row matrix in exactly the column order the model was trained on."""
    return pd.DataFrame([[1 if g in gene_set else 0 for g in features]],
                        columns=features)


def _explainer(drug: str, dataset: str, model):
    """Cache one SHAP explainer per antibiotic and dataset.

    Keyed on both: each dataset has its own model for the same drug, and an
    explainer built for one would return another model's attributions.
    """
    key = (dataset, drug)
    if key not in _EXPLAINERS:
        _EXPLAINERS[key] = shap.TreeExplainer(model)
    return _EXPLAINERS[key]


def _confidence(gene_set: set[str], dataset: str = DEFAULT_DATASET) -> dict:
    """How many of this dataset's training isolates look like this one.

    Jaccard similarity against the training isolates only. Held-out isolates
    are excluded from the reference set, so an isolate taken from the held-out
    list cannot match itself and be reported as familiar.
    """
    X = load_training_data(dataset)["X"]
    x = np.array([1 if g in gene_set else 0 for g in X.columns])
    matrix = X.to_numpy()

    intersection = matrix @ x
    union = matrix.sum(axis=1) + x.sum() - intersection
    jaccard = np.divide(intersection, np.maximum(union, 1))

    n_similar = int((jaccard >= SIMILARITY_THRESHOLD).sum())
    level = "high" if n_similar >= 10 else "medium" if n_similar >= 3 else "low"

    return {
        "level": level,
        "n_similar_in_training": n_similar,
        "max_similarity": round(float(jaccard.max()), 3),
        "threshold": SIMILARITY_THRESHOLD,
    }


def predict_isolate(gene_set, dataset: str = DEFAULT_DATASET,
                    antibiotics=ANTIBIOTICS, top_n: int = 5) -> dict:
    """Run rules, models, SHAP and the confidence check for one isolate.

    `dataset` chooses which dataset's models answer. The rules do not depend on
    it: they are read from the biology, so every dataset gets the same rule
    call and a comparison between datasets is a comparison between models
    alone.
    """
    gene_set = set(gene_set)
    result = {
        "dataset": dataset,
        "genes_found": sorted(gene_set),
        "n_genes": len(gene_set),
        "confidence": _confidence(gene_set, dataset),
        "predictions": {},
    }

    for drug in antibiotics:
        bundle = load_model(drug, dataset)
        model, features = bundle["model"], bundle["features"]
        x = _feature_vector(gene_set, features)

        probability = float(model.predict_proba(x)[0, 1])
        model_call = "R" if probability >= 0.5 else "S"

        shap_values = _explainer(drug, dataset, model).shap_values(x)[0]
        order = np.argsort(np.abs(shap_values))[::-1][:top_n]
        top_features = [
            {"gene": features[i],
             "present": int(x.iloc[0, i]),
             "shap": round(float(shap_values[i]), 3)}
            for i in order if abs(shap_values[i]) > 1e-6
        ]

        explain = RULES[drug]
        rule_call, rule_reason = explain(gene_set)

        result["predictions"][drug] = {
            "rule": {"call": rule_call, "reason": rule_reason},
            "model": {"call": model_call, "probability": round(probability, 3)},
            "agreement": rule_call == model_call,
            "top_features": top_features,
        }

    return result