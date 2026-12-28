# Example inputs

Two worked examples for the application's second input mode, **AMRFinderPlus
`.tsv` upload**.

| File | Isolate | Split | Why it is here |
| --- | --- | --- | --- |
| `SAMEA8948611_amrfinder.tsv` | EBI | **held out** | The honest demonstration: no model has seen it |
| `SAMN02141982_amrfinder.tsv` | NCBI | **training** | A harder case, and a caution — read below |

## Provenance — read this before citing either file

Neither file was produced by running AMRFinderPlus. Both were rebuilt from the
gene calls the datasets already publish, laid out in the 22 columns
AMRFinderPlus writes, with the detection categories mapped onto the
corresponding `Method` values (`COMPLETE` → `EXACTX`, `POINT` → `POINTX`,
`PARTIAL_END_OF_CONTIG` → `PARTIAL_CONTIG_ENDX`).

Gene symbols, mutation names and detection categories are the real values for
each isolate. Coordinates, contig names, lengths and identity percentages are
fillers and carry no information.

Either file can be regenerated:

```bash
python scripts/make_example_tsv.py ebi SAMEA8948611
```

Running AMRFinderPlus itself was left out of the project: its Bioconda package
is Linux and macOS only, and the Docker/WSL route was judged too risky to
carry into a demonstration week. The application therefore accepts an
AMRFinderPlus report rather than producing one.

`tests/test_predict.py` asserts that the upload path and the dataset path
return the same gene set, so the two cannot drift apart silently.

---

## `SAMEA8948611` — held out, and the one to demonstrate with

Fourteen genes, all of them passing the confidence filter. The isolate is
held out of the EBI split, so no model on the page was fitted to it or to any
of its close relatives, and it carries four laboratory results to check the
prediction against.

| Antibiotic | Laboratory | Rule | Model |
| --- | --- | --- | --- |
| Meropenem | S | S | S (0%) |
| Ciprofloxacin | R | R | R (98%) |
| Gentamicin | R | R | R (100%) |
| TMP-SMX | **R** | **S** | **R (99%)** |

The model matches the laboratory on all four. The rule misses
trimethoprim-sulfamethoxazole: the isolate carries `sul2` but no `dfr` gene,
and the rule requires both halves of the combination to be defeated before it
will call resistance. The laboratory disagrees with that reasoning, and the
model — which is not bound to it — gets the answer right.

It is also the clearest cross-dataset case in the repository. On
ciprofloxacin the NCBI model gives 2% and the EBI model 98%; on TMP-SMX, 30%
against 99%. The laboratory says resistant to both, so here the selected
model is right and the other is not. The same isolate, the same genes, two
collections — and two different answers.

## `SAMN02141982` — in the training set, so read its numbers carefully

**This isolate is part of the NCBI training set.** The NCBI model has seen it,
and its probabilities on this file are optimistic for that reason alone. The
confidence panel says as much indirectly — it reports a training isolate at a
Jaccard similarity of 1.00, meaning an identical gene profile was in the
training data. The file is kept because the biology is interesting, not
because the prediction is impressive.

Nineteen rows go in and sixteen genes come out: the `blaKPC` call is truncated
at a contig edge (`PARTIAL_CONTIG_ENDX`) and is dropped, as are `blaOXA` and
`aadA1`.

The rule therefore reports "no known carbapenemase gene found" and calls the
isolate susceptible to meropenem. The model calls it resistant at 80%, and the
laboratory agrees — the isolate is resistant to all four antibiotics.

SHAP shows what moved the model, and it is not a single clean story:

| Gene | Contribution |
| --- | --- |
| `ompK36_D135DGD` | **+1.66** |
| `gyrA_D87N` | +1.28 |
| `parC_S80I` | +0.65 |
| `aac(6')-Ib-cr5` (absent) | −0.55 |
| `blaKPC-2` (absent) | −0.53 |

The strongest feature is a loop-3 insertion in the OmpK36 porin. Porin loss
restricts carbapenem entry and is a documented resistance mechanism that the
gene catalogue cannot express, so that part is a genuine mechanism the rule
has no way to reach.

The second and third are `gyrA_D87N` and `parC_S80I` — **quinolone** target
mutations, driving a **carbapenem** prediction. They confer no carbapenem
resistance. They are carried by the lineages that also carry carbapenemases,
and the model has learned the association. That is the signal RQ3 exists to
measure, visible here in a single isolate.

The honest reading is therefore neither "the isolate has no carbapenemase" nor
"the model found porin loss on its own". It is that the assembly left the
carbapenemase call unresolved, the model reached the right answer partly from
an independent mechanism and partly from co-resistance, and the only reason
anyone can tell those two apart is that the attributions are on the screen.
