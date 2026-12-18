# Beyond the Resistance Catalog

**Lineage-aware machine learning for antibiotic resistance prediction in _Klebsiella pneumoniae_.**

Machine learning models predict antibiotic resistance from bacterial genomes with reported accuracies above 90%. This project asks a harder question: _how much of that performance is actually machine learning?_

The answer, measured on 1,606 clinical isolates, is: **less than you would think.**

---

## Key finding

For ciprofloxacin, a naive study comparing a simple gene rule against a cross-validated model would report a **0.133 gain in balanced accuracy** and call it the contribution of machine learning. Decomposing that gain shows otherwise:

| Stage                                                    | Balanced accuracy | Gain       | What it actually is                 |
| -------------------------------------------------------- | ----------------- | ---------- | ----------------------------------- |
| 1. Naive rule (any QRDR mutation)                        | 0.788             | —          | A poorly designed baseline          |
| 2. Biology-informed rule (2+ QRDR mutations **or** PMQR) | 0.877             | **+0.089** | Better rule design — not ML         |
| 3. XGBoost, lineage-grouped CV                           | 0.912             | **+0.035** | Genuine ML contribution             |
| 4. XGBoost, random CV                                    | 0.921             | **+0.009** | Lineage leakage — measurement error |

**67% of the apparent ML advantage came from a weak baseline. 7% came from data leakage. Only 26% was real.**

The second finding is methodological: **lineage leakage is a property of the feature set, not of the model.** Training on only the 19 causally relevant genes raised accuracy _and_ almost eliminated the leakage effect (−0.008 vs −0.026 for the non-causal features).

---

## The problem

Bacteria reproduce clonally, so public genome databases are full of near-identical isolates. Under a random train/test split, a model can see a close relative of every test isolate during training. It then scores highly by recognising the lineage rather than learning the resistance mechanism.

This project measures three things on the same dataset:

- **RQ1 — ML contribution.** How far does a model beat a rule built from known resistance genes?
- **RQ2 — Lineage leakage.** How much does the score drop when isolates from the same SNP cluster are kept in the same fold?
- **RQ3 — Explainability.** Does the model rely on genuine resistance determinants, or on lineage-correlated markers?
- **RQ4 — LLM faithfulness.** When an LLM turns the model output into a readable report, does it stay inside the facts it was given?

An accompanying Streamlit application turns the pipeline into a usable tool: it predicts resistance for a single isolate, shows the rule and the model side by side, reports which genes drove the decision, flags isolates unlike anything in the training data, and generates a written report whose faithfulness is automatically checked.

---

## Results

### Model performance

Balanced accuracy, 5-fold cross-validation. _Grouped_ keeps every SNP cluster inside a single fold.

**Meropenem** — 1,364 isolates (727 R / 637 S)

| Model                        | Random CV | Grouped CV |
| ---------------------------- | --------- | ---------- |
| Rule (carbapenemase families) | 0.902     | 0.902      |
| Logistic Regression          | 0.900     | 0.891      |
| XGBoost                      | 0.901     | 0.892      |

Under a lineage-aware split, **both models fall below the rule** by 0.010. Meropenem resistance in this dataset is almost fully explained by the presence of a carbapenemase gene, leaving nothing for a model to add.

**Ciprofloxacin** — 1,362 isolates (960 R / 402 S)

| Model                               | Random CV | Grouped CV |
| ----------------------------------- | --------- | ---------- |
| Rule (narrow: any QRDR mutation)    | 0.788     | 0.788      |
| Rule (refined: 2+ QRDR **or** PMQR) | 0.877     | 0.877      |
| Logistic Regression (160 genes)     | 0.915     | 0.896      |
| XGBoost (160 genes)                 | 0.920     | 0.899      |
| **XGBoost (19 causal genes)**       | **0.921** | **0.912**  |

Here machine learning does add something, and the gain survives the lineage-aware split. The contribution is real but modest: +0.035 over a well-designed rule, confirmed across 25 folds (5 seeds x 5 folds), where XGBoost led in 22 of 25.

### Where the leakage comes from

| Feature set                 | Random CV | Grouped CV | Leakage    |
| --------------------------- | --------- | ---------- | ---------- |
| Causal genes only (19)      | 0.921     | **0.912**  | **−0.008** |
| Non-causal genes only (141) | 0.883     | 0.857      | −0.026     |
| All genes (160)             | 0.920     | 0.899      | −0.021     |

Removing 141 features **improved** out-of-lineage generalisation. The leakage lives almost entirely in the non-causal features. This predicts that k-mer and pan-genome studies, which carry orders of magnitude more non-causal features, suffer far larger leakage.

### What the model learned

Mean absolute SHAP values, ciprofloxacin:

| Gene        | SHAP | Type                      |
| ----------- | ---- | ------------------------- |
| parC_S80I   | 1.82 | QRDR mutation             |
| gyrA_S83I   | 1.08 | QRDR mutation             |
| qnrS1       | 0.70 | PMQR                      |
| qnrB1       | 0.67 | PMQR                      |
| blaCTX-M-15 | 0.49 | not causal for quinolones |

The top four features are all causal quinolone determinants. `parC_S80I` ranking first is not a coincidence: quinolone mutations accumulate in order (gyrA first, then parC), so the presence of parC is effectively a marker for "double mutant". It appears in 740 isolates; the group with 2+ QRDR mutations contains 728. The model independently rediscovered the threshold found by direct analysis of the data.

Across all 160 features, the 19 causal genes take **49.5%** of the model's attention — 2.6% per gene, against 0.36% per gene for the remaining 141.

### The mechanism behind the refined rule

Resistance does not rise gradually with mutation count. It is a sharp threshold:

| QRDR mutations | Isolates | Resistant |
| -------------- | -------- | --------- |
| 0              | 510      | 38%       |
| 1              | 124      | 32%       |
| 2              | 417      | **99.3%** |
| 3              | 311      | **99.7%** |

Among isolates with no QRDR mutation, carrying a PMQR gene raises the resistance rate from **4.9%** to **70.0%**.

Every error made by the naive rule is explained by these two tables: 84 of its 88 false positives come from the single-mutation group, and 184 of its 196 false negatives carry a PMQR gene.

### Report faithfulness (RQ4)

The written report is produced by a local language model (`llama3.2:3b`, served by Ollama) from the structured prediction output. A fluent but wrong sentence is more dangerous than no sentence at all, so every report is checked automatically against the data it was given. Twenty isolates, fixed seed, nothing filtered by hand:

| Check                                            | Result  |
| ------------------------------------------------ | ------- |
| Reports generated without failure                | 20 / 20 |
| Mentions a gene that was never supplied          | **0%**  |
| Describes a supplied-as-absent gene as present   | **30%** |
| States a resistance call contradicting the model | **15%** |
| States the confidence level in words             | 90%     |
| Carries the research-use disclaimer              | 90%     |
| Mean genes mentioned per report                  | 4.4     |

**The failure mode is not fabrication.** The model never invented a gene: every gene it named had been supplied in the prompt. What it misread was _absence_ — in 6 of 20 reports a gene listed as `present: 0` was described as though the isolate carried it, and in 3 of 20 the resistance call was reversed.

The distinction is practical. Invention would be a property of the model and hard to fix; misreading structured negative evidence is a property of the prompt and the data format, and is addressable. Adding an explicit "how to read the data" block to the prompt raised the rate at which the report states its own confidence level from 70% to 90% in a second measurement on the same isolates.

This is the project's argument applied to itself: the interpretation layer is the most convincing-looking component in the system and the least reliable one, and the only reason its error rate is known is that it was measured. The check runs inside the application on every report.

---

## The application

```bash
streamlit run app/streamlit_app.py
```

![Overview of the application](docs/01-overview.png)

_Rule and model side by side for both antibiotics. The confidence check at the top reports how many training isolates resemble this one, and the laboratory AST result is shown for comparison._

For one isolate the app reports:

- **Rule and model side by side**, with an explicit warning when they disagree
- **Resistance probability** per antibiotic
- **Per-isolate SHAP values** — which genes drove this particular decision
- **A confidence check**: how many training isolates resemble this one (Jaccard similarity ≥ 0.70). This turns the RQ2 finding into a safety feature — the user is warned when the model is extrapolating to an unfamiliar lineage.
- **A generated report**, with an automatic faithfulness check that flags genes mentioned but not present, and statements contradicting the model

![Per-isolate evidence](docs/02-evidence.png)

_SHAP contributions for this isolate. Note that for meropenem the model uses the porin mutations `ompK35` and `ompK36` alongside the carbapenemase — a mechanism the rule cannot express._

![Generated report and faithfulness check](docs/03-report.png)

_The written report and its automatic faithfulness check (RQ4): every gene mentioned in the text is verified against the genes actually found in the isolate._

Input is either an isolate from the dataset or an AMRFinderPlus `.tsv` file. The LLM backend is pluggable (`template`, `ollama`, `anthropic`); the template backend requires no model and is always available, so the app never fails during a demo.

---

## Repository structure

```
beyond-the-resistance-catalog/
├── src/
│   ├── data.py       # loading, parsing, feature matrix, labels, lineage groups
│   ├── rules.py      # rule-based baselines and their human-readable reasons
│   ├── models.py     # training and persistence
│   ├── predict.py    # single-isolate prediction, SHAP, confidence check
│   └── llm.py        # report generation and faithfulness measurement (RQ4)
├── app/
│   └── streamlit_app.py
├── notebooks/
│   ├── 01_data_exploration.ipynb   # data preparation, RQ-free exploration
│   ├── 02_models.ipynb             # RQ1, RQ2, RQ3 experiments
│   └── 03_pipeline_test.ipynb      # checks that src/ reproduces the notebooks
├── models/           # trained models + stored training matrix
├── results/          # result tables (CSV)
└── data/             # not tracked in git; see Data below
```

---

## Installation

Requires Python 3.12 or newer.

```bash
git clone https://github.com/mehmetacgz458/beyond-the-resistance-catalog.git
cd beyond-the-resistance-catalog

python -m venv .venv
.venv\Scripts\activate        # Windows
source .venv/bin/activate     # macOS / Linux

pip install -r requirements.txt
```

Run the test suite from the repository root:

```bash
pytest -q
```

---

## Data

The dataset is not redistributed here. NCBI explicitly notes that Pathogen Detection accessions are **not archival**, so the exact table changes over time; downloading it yourself is the correct procedure.

1. Open the [NCBI Pathogen Detection Isolates Browser](https://www.ncbi.nlm.nih.gov/pathogens/isolates/)
2. Search:
   ```
   taxgroup_name:"Klebsiella pneumoniae" AND (AST_phenotypes:meropenem* OR AST_phenotypes:ciprofloxacin*)
   ```
3. Under **Choose columns**, enable `AST phenotypes` (not shown by default)
4. **Download** → Data type: _Table_, Type: _Tab-delimited (.tsv)_
5. Save to `data/raw/`

The run reported here was downloaded on **2026-11-22** and returned **1,608 isolates across 472 SNP clusters**.

---

## Reproducing the results

```bash
# 1. Train and save the models (writes to models/)
python -c "from src.models import train_and_save; \
           train_and_save('data/raw/kpneumoniae_ast_2026-11-22.tsv')"

# 2. Run the full experiment suite
jupyter notebook notebooks/02_models.ipynb

# 3. Measure report faithfulness (RQ4; needs Ollama running)
python -c "from src.rq4 import measure_faithfulness, summarise; \
           t = measure_faithfulness('data/raw/kpneumoniae_ast_2026-11-22.tsv', \
                                    n_isolates=20, backend='ollama', \
                                    model='llama3.2:3b', seed=42); \
           print(summarise(t))"

# 4. Launch the demo
streamlit run app/streamlit_app.py
```

Result tables are written to `results/`:

| File                      | Contents                                          |
| ------------------------- | ------------------------------------------------- |
| `rq1_rq2_sonuclar.csv`    | All model/split combinations for both antibiotics |
| `cipro_ayristirma.csv`    | The four-stage decomposition shown above          |
| `rq3_ozellik_setleri.csv` | Causal vs non-causal feature set experiment       |
| `shap_onem_cipro.csv`     | Mean absolute SHAP value per gene                 |
| `rq4_faithfulness.csv`    | Per-isolate report faithfulness checks            |

All randomness is seeded (`random_state=42`); re-running reproduces the published numbers exactly.

---

## Method notes

Decisions that materially affect the results, stated explicitly:

- **Deduplication.** Two BioSamples appeared twice (re-analysed by NCBI at a later date). The most recent record was kept. 1,608 → 1,606 isolates.
- **Gene calls.** Only `COMPLETE` and `POINT` detections were used — 94.6% of all calls. `PARTIAL`, `PARTIAL_END_OF_CONTIG`, `MISTRANSLATION` and `HMM` were dropped because the gene cannot be assumed functional.
- **Rare genes.** Genes seen in fewer than 10 isolates were removed: 594 → 160 features. Rare features add noise and make memorisation easier.
- **Labels.** Only `R` and `S` were used. `I`, `ND` and `SDD` were dropped, as assigning them to either class is contestable.
- **Lineage groups.** The 610 isolates with no SNP cluster were _not_ discarded; each became its own group. An isolate with no close relative in the database cannot leak. Total: 1,082 groups, 177 of which hold two or more isolates (largest: 30).
- **Carbapenemases are matched by family, not by a fixed allele list.** Any numbered allele of `blaKPC`, `blaNDM`, `blaIMP` or `blaVIM` counts, plus the OXA-48-like branch of class D. An earlier version of this rule listed the eight alleles that were frequent in this dataset, which silently reported rare carbapenemases such as `blaKPC-4` as absent and cost the rule 0.006 balanced accuracy. Which alleles happen to be common is a property of one dataset, not of the biology. `blaOXA-1`, `blaOXA-2`, `blaOXA-9` and `blaOXA-10` are narrow-spectrum oxacillinases and are excluded despite the shared prefix; a bare `blaKPC` or `blaOXA` with no allele number is excluded as unresolvable.
- **Rules are scored on full gene sets, not on the feature matrix.** The matrix keeps only genes seen in at least ten isolates, which is a modelling decision taken to limit noise. A rule is a biology lookup and must see every gene the isolate carries, so the evaluation calls the same function the application calls.
- **Efflux pumps.** `oqxA` / `oqxB` are intrinsic to _K. pneumoniae_ and present in nearly every isolate, so they are excluded from every rule.

---

## Limitations

- **The refined ciprofloxacin rule was designed after inspecting the data.** Its score should be read as optimistic relative to a pre-registered rule. The biology it encodes (gyrA + parC double mutation, PMQR contribution) is established in the literature and was confirmed, not discovered, here.
- **AST data is submitter-reported.** NCBI performs basic quality control but does not vet the methods behind submitted susceptibility results.
- **Two antibiotics only.** Meropenem and ciprofloxacin were chosen for contrasting mechanisms (single-gene vs combinatorial). The conclusions should not be assumed to generalise to other drug classes.
- **Features are curated resistance genes, not whole genomes.** This is why the leakage effect measured here is smaller than that reported for k-mer-based studies — and the RQ3 experiment explains the mechanism.
- **The demo selects isolates that were part of training.** Predictions shown for dataset isolates are therefore optimistic; the interface states this.
- **Report faithfulness was measured on 20 isolates with a single local model.** The RQ4 rates are indicative rather than precise; a larger sample and a second model would tighten them.
- **The faithfulness check is heuristic.** It matches gene names and a small set of negation and resistance phrases against the report text. It can miss a paraphrase that never names a gene, and it verifies stated facts only, not reasoning.
- **OXA-48-like alleles are weak predictors of meropenem resistance here.** Eight of the nine isolates carrying `blaOXA-204` were susceptible, consistent with the weak carbapenem hydrolysis reported for this branch. They are kept in the rule because the rule is specified from biology rather than tuned on this dataset; excluding them would raise its balanced accuracy to 0.907.
- **Research use only.** This tool must not be used for clinical decisions.

---

## Future work

The natural continuation is to move beyond the curated catalogue: build the feature matrix from the pan-genome (Bakta/Prokka + Panaroo) or from k-mers, and ask whether leaving the known-gene catalogue finds genuinely new signal or merely more lineage memorisation. The RQ3 result gives that study a concrete, testable hypothesis. Assembly accessions for 1,334 isolates are already present in the downloaded table.

---

## Author

**Mehmet Açıkgöz** — Software Engineering, Adana Alparslan Türkeş Science and Technology University (ATÜ)
Final-year project, 2026–2027.

## License

MIT — see [LICENSE](LICENSE).

## Acknowledgements

Genomic and susceptibility data from the [NCBI Pathogen Detection](https://www.ncbi.nlm.nih.gov/pathogens/) project. Resistance gene calls produced by [AMRFinderPlus](https://github.com/ncbi/amr).
