# Example input

`SAMN02141982_amrfinder.tsv` is a worked example for the application's second
input mode, **AMRFinderPlus `.tsv` upload**.

## Provenance — read this before citing it

This file was **not** produced by running AMRFinderPlus. It was reconstructed
from the gene calls that NCBI Pathogen Detection publishes for BioSample
`SAMN02141982`, laid out in the 22-column format AMRFinderPlus writes, with the
detection categories mapped onto the corresponding `Method` values
(`COMPLETE` → `EXACTX` / `ALLELEX`, `POINT` → `POINTX`,
`PARTIAL_END_OF_CONTIG` → `PARTIAL_CONTIG_ENDX`).

Gene symbols, mutation names and detection categories are the real values for
this isolate. Coordinates, contig names, lengths and identity percentages are
plausible fillers and carry no information.

Running AMRFinderPlus itself was left out of the project: its Bioconda package
is Linux and macOS only, and the Docker/WSL route was judged too risky to carry
into a demo week. The application therefore accepts an AMRFinderPlus report
rather than producing one.

## What it demonstrates

The isolate is resistant to meropenem, and no carbapenemase survives the
confidence filter — its `blaKPC` call is truncated at a contig edge
(`PARTIAL_CONTIG_ENDX`) and is dropped, as are `blaOXA` and `aadA1`. Nineteen
rows go in, sixteen genes come out.

The rule therefore reports "no known carbapenemase gene found" and calls the
isolate susceptible. The model calls it resistant, and SHAP shows why: its two
strongest features are `ompK35_E42RfsTer47` and `ompK36_D135DGD`, a truncated
OmpK35 porin and a loop-3 insertion in OmpK36. Porin loss restricts carbapenem
entry and is a documented resistance mechanism that the gene catalogue cannot
express.

The honest reading is not "the isolate has no carbapenemase". It is that the
assembly left the carbapenemase call unresolved, and the model reached the
right answer from an independent mechanism.

## Expected result

Uploading this file should reproduce exactly what the dataset isolate
`SAMN02141982` produces in the first input mode — same sixteen genes, same
calls. `tests/test_predict.py` asserts the gene set, so the two paths cannot
drift apart silently.
