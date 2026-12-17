"""Single-isolate prediction: rule, model, SHAP reasoning and confidence."""

import numpy as np
import pandas as pd
import shap

from .data import extract_genes
from .models import ANTIBIOTICS, load_model, load_training_data
from .rules import RULES

SIMILARITY_THRESHOLD = 0.70

# AMRFinderPlus renamed some columns between major versions.
GENE_COLUMNS = ("Element symbol", "Gene symbol")
CONFIDENT_METHODS = ("ALLELE", "EXACT", "BLAST", "POINT")

_EXPLAINERS: dict = {}


def genes_from_dataset(df: pd.DataFrame, biosample: str) -> set[str]:
    """Gene set of one isolate taken from the NCBI table."""
    row = df.loc[df["BioSample"] == biosample]
    if row.empty:
        raise ValueError(f"BioSample {biosample} not found")
    return extract_genes(row["AMR genotypes"].iloc[0])


def genes_from_amrfinder_tsv(path) -> set[str]:
    """Gene set from an AMRFinderPlus output file (confident calls only)."""
    df = pd.read_csv(path, sep="\t")
    gene_col = next((c for c in GENE_COLUMNS if c in df.columns), None)
    if gene_col is None:
        raise ValueError(f"No gene symbol column found. Columns: {list(df.columns)}")
    if "Method" in df.columns:
        keep = df["Method"].astype(str).str.upper().str.startswith(CONFIDENT_METHODS)
        df = df[keep]
    return set(df[gene_col].astype(str).str.strip())


def _feature_vector(gene_set: set[str], features: list[str]) -> pd.DataFrame:
    """One-row matrix in exactly the column order the model was trained on."""
    return pd.DataFrame([[1 if g in gene_set else 0 for g in features]],
                        columns=features)


def _explainer(drug: str, model):
    """Cache one SHAP explainer per antibiotic."""
    if drug not in _EXPLAINERS:
        _EXPLAINERS[drug] = shap.TreeExplainer(model)
    return _EXPLAINERS[drug]


def _confidence(gene_set: set[str]) -> dict:
    """How many training isolates look like this one (Jaccard similarity)."""
    X = load_training_data()["X"]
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


def predict_isolate(gene_set, antibiotics=ANTIBIOTICS, top_n: int = 5) -> dict:
    """Run rules, models, SHAP and the confidence check for one isolate."""
    gene_set = set(gene_set)
    result = {
        "genes_found": sorted(gene_set),
        "n_genes": len(gene_set),
        "confidence": _confidence(gene_set),
        "predictions": {},
    }

    for drug in antibiotics:
        bundle = load_model(drug)
        model, features = bundle["model"], bundle["features"]
        x = _feature_vector(gene_set, features)

        probability = float(model.predict_proba(x)[0, 1])
        model_call = "R" if probability >= 0.5 else "S"

        shap_values = _explainer(drug, model).shap_values(x)[0]
        order = np.argsort(np.abs(shap_values))[::-1][:top_n]
        top_features = [
            {"gene": features[i],
             "present": int(x.iloc[0, i]),
             "shap": round(float(shap_values[i]), 3)}
            for i in order if abs(shap_values[i]) > 1e-6
        ]

        _, explain = RULES[drug]
        rule_call, rule_reason = explain(gene_set)

        result["predictions"][drug] = {
            "rule": {"call": rule_call, "reason": rule_reason},
            "model": {"call": model_call, "probability": round(probability, 3)},
            "agreement": rule_call == model_call,
            "top_features": top_features,
        }

    return result