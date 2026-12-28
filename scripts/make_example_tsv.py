"""Write an AMRFinderPlus-format .tsv for one isolate in the datasets.

The application's second input mode takes an AMRFinderPlus report. Running
AMRFinderPlus itself is outside this project (see examples/README.md), so the
example inputs are rebuilt from the gene calls the datasets already carry,
laid out in the 22 columns AMRFinderPlus writes.

Gene symbols and detection categories are the isolate's real values.
Coordinates, contig names, lengths and identity percentages are fillers and
carry no information: nothing downstream reads them, and inventing them is
the honest alternative to implying a genome assembly that was never run.

    python scripts/make_example_tsv.py ebi SAMEA8948611

Writes examples/<biosample>_amrfinder.tsv.
"""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.data import load_raw_data, parse_pairs          # noqa: E402
from src.datasets import DATASETS, raw_path              # noqa: E402

COLUMNS = [
    "Protein id", "Contig id", "Start", "Stop", "Strand", "Element symbol",
    "Element name", "Scope", "Type", "Subtype", "Class", "Subclass", "Method",
    "Target length", "Reference sequence length", "% Coverage of reference",
    "% Identity to reference", "Alignment length",
    "Closest reference accession", "Closest reference name",
    "HMM accession", "HMM description",
]

# The datasets record how confidently each gene was called; AMRFinderPlus
# records the same thing under different names. src/predict.py reads the
# Method column and keeps ALLELE/EXACT/BLAST/POINT/COMPLETE, which is the
# same set src/data.py keeps as COMPLETE/POINT - so an isolate reaches the
# same gene set through either input mode, and tests/test_predict.py holds
# the two together.
METHOD = {
    "COMPLETE": "EXACTX",
    "POINT": "POINTX",
    "PARTIAL": "PARTIALX",
    "PARTIAL_END_OF_CONTIG": "PARTIAL_CONTIG_ENDX",
    "HMM": "HMM",
    "MISTRANSLATION": "INTERNAL_STOP",
}


def rows_for(gene_calls: dict[str, str]):
    start = 1200
    for index, (gene, category) in enumerate(sorted(gene_calls.items()), 1):
        length = 300 + (index * 37) % 500
        point = category == "POINT"
        yield [
            f"contig{index:02d}_1", f"contig{index:02d}", str(start),
            str(start + length * 3), "+" if index % 2 else "-",
            gene, f"{gene} resistance determinant", "core", "AMR",
            "POINT" if point else "AMR", "ANTIBIOTIC", "ANTIBIOTIC",
            METHOD.get(category, "EXACTX"),
            str(length), str(length), "100.00", "100.00", str(length),
            "NA", f"{gene} reference", "NA", "NA",
        ]
        start += length * 3 + 400


def main() -> None:
    if len(sys.argv) != 3 or sys.argv[1] not in DATASETS:
        sys.exit(f"usage: {sys.argv[0]} {{{'|'.join(DATASETS)}}} <biosample>")
    dataset, biosample = sys.argv[1], sys.argv[2]

    frame = load_raw_data(raw_path(dataset)).set_index("BioSample")
    if biosample not in frame.index:
        sys.exit(f"{biosample} is not in the {dataset} dataset")

    calls = parse_pairs(frame.loc[biosample, "AMR genotypes"])
    out = ROOT / "examples" / f"{biosample}_amrfinder.tsv"
    with out.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("\t".join(COLUMNS) + "\n")
        for row in rows_for(calls):
            handle.write("\t".join(row) + "\n")

    kept = sum(1 for c in calls.values() if c in ("COMPLETE", "POINT"))
    print(f"{out.relative_to(ROOT)}: {len(calls)} rows, "
          f"{kept} of them pass the confidence filter")


if __name__ == "__main__":
    main()
