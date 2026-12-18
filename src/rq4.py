"""RQ4: measure report faithfulness over many isolates, not just one."""

import random
from pathlib import Path

import pandas as pd

from .data import load_raw_data
from .llm import check_faithfulness, generate_report
from .models import load_training_data
from .predict import genes_from_dataset, predict_isolate

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"


def measure_faithfulness(raw_path: str,
                         n_isolates: int = 20,
                         backend: str = "ollama",
                         model: str = "llama3.2:3b",
                         seed: int = 42) -> pd.DataFrame:
    """Generate one report per sampled isolate and score each one.

    Writes results/rq4_faithfulness.csv and returns the per-isolate table.
    """
    df = load_raw_data(raw_path)
    vocabulary = list(load_training_data()["genes"])
    samples = random.Random(seed).sample(list(df["BioSample"]), n_isolates)

    rows = []
    for index, biosample in enumerate(samples, start=1):
        result = predict_isolate(genes_from_dataset(df, biosample))
        report = generate_report(result, backend=backend, model=model)
        check = check_faithfulness(report, result, vocabulary)
        rows.append({
            "biosample": biosample,
            "llm_failed": report.startswith("[LLM unavailable"),
            "genes_mentioned": check["genes_mentioned"],
            "n_invented": len(check["unsupported_genes"]),
            "invented_genes": "; ".join(check["unsupported_genes"]),
            "n_absent_as_present": len(check["absent_genes_stated_as_present"]),
            "absent_as_present": "; ".join(check["absent_genes_stated_as_present"]),
            "n_absent_negated": len(check["absent_genes_correctly_negated"]),
            "error_rate": check["error_rate"],
            "n_call_mismatches": len(check["call_mismatches"]),
            "call_mismatches": "; ".join(check["call_mismatches"]),
            "confidence_level_stated": check["confidence_level_stated"],
            "disclaimer_present": check["disclaimer_present"],
            "report_chars": len(report),
        })
        print(f"  {index}/{n_isolates}  {biosample}", flush=True)

    table = pd.DataFrame(rows)
    RESULTS.mkdir(exist_ok=True)
    table.to_csv(RESULTS / "rq4_faithfulness.csv", index=False)
    return table


def summarise(table: pd.DataFrame) -> dict:
    """Aggregate rates, computed over the reports the LLM actually produced."""
    ok = table[~table["llm_failed"]]
    if ok.empty:
        return {"isolates_scored": 0, "llm_failures": int(table["llm_failed"].sum())}
    return {
        "isolates_scored": len(ok),
        "llm_failures": int(table["llm_failed"].sum()),
        "with_invented_gene": f"{(ok['n_invented'] > 0).mean():.1%}",
        "with_absent_gene_as_present": f"{(ok['n_absent_as_present'] > 0).mean():.1%}",
        "with_call_mismatch": f"{(ok['n_call_mismatches'] > 0).mean():.1%}",
        "confidence_level_stated": f"{ok['confidence_level_stated'].mean():.1%}",
        "disclaimer_present": f"{ok['disclaimer_present'].mean():.1%}",
        "mean_genes_mentioned": round(ok["genes_mentioned"].mean(), 1),
        "mean_error_rate": round(ok["error_rate"].mean(), 3),
    }