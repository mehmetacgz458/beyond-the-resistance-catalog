# Beyond the Resistance Catalog

**Lineage-aware machine learning for antibiotic resistance prediction in _Klebsiella pneumoniae_.**

Machine learning models predict antibiotic resistance from bacterial genomes with reported accuracies above 90%. This project asks a harder question: _how much of that performance is actually machine learning?_

The answer, measured on two independently assembled collections totalling 6,424 clinical isolates, four antibiotics and eight models, is: **less than you would think, and the gap is not where people look for it.**

---

## Key findings

**1. The model beats a well-built rule on four of eight dataset-drug pairs, and three of those four margins are negligible.**

Decomposing the distance between a naive baseline and the model, averaged over all eight pairs:

| Stage | Mean gain | Range | Positive on |
| --- | --- | --- | --- |
| Naive rule → biology-informed rule | **+0.103** | −0.148 to +0.270 | 6 of 8 |
| Refined rule → XGBoost, grouped CV | +0.020 | −0.026 to +0.170 | 3 of 8 |
| Grouped CV → random CV (leakage) | +0.002 | −0.005 to +0.009 | 5 of 8 |

Baseline design is five times the size of the machine learning term. And the machine learning term rests entirely on one pair: EBI trimethoprim-sulfamethoxazole, at +0.170, where the rule is broken by missing gene calls rather than outperformed. **Excluding it, the mean machine learning contribution is −0.001.**

**2. Lineage leakage is a property of the feature set, not of the model.** Restricting the model to genes with a known mechanism against the drug leaves almost no leakage; the genes without one carry nearly all of it. Replicated independently in both datasets:

| Feature set | Leakage, NCBI | Leakage, EBI | Mean grouped score |
| --- | --- | --- | --- |
| Causal only (9–25 genes) | **−0.003** | **−0.001** | 0.91 |
| Non-causal only (186–202 genes) | **−0.037** | **−0.063** | 0.83 |
| All genes (211) | −0.015 | −0.026 | 0.90 |

An order of magnitude, in two independently annotated datasets. This predicts that k-mer and pan-genome studies, which carry orders of magnitude more non-causal features, suffer far larger leakage.

**3. The same species, called twice by two groups, does not agree with itself.** Both collections ran AMRFinderPlus, with reference databases 17 months apart. 28 of 107 shared genes differ five-fold or more in prevalence. A rule that scores 0.938 on one source scores **0.683** on the other, because the genes it needs were not called. Across 1,117 held-out isolates, **40% receive opposite calls from the two datasets on at least one antibiotic.**

---

## The problem

Bacteria reproduce clonally, so public genome databases are full of near-identical isolates. Under a random train/test split, a model can see a close relative of every test isolate during training. It then scores highly by recognising the lineage rather than learning the resistance mechanism.

The project measures five things:

- **RQ1 — ML contribution.** How far does a model beat a rule built from known resistance genes?
- **RQ2 — Lineage leakage.** How much does the score drop when isolates from the same SNP cluster are kept in the same fold?
- **RQ3 — Explainability.** Does the model rely on genuine resistance determinants, or on lineage-correlated markers?
- **RQ4 — LLM faithfulness.** When a language model turns the output into a readable report, does it stay inside the facts it was given?
- **RQ5 — Pipeline dependence.** Do two groups annotating the same species with the same tool produce the same answer?

An accompanying Streamlit application turns the pipeline into a usable tool: it predicts resistance for a single isolate, shows the rule and both datasets' models side by side, reports which genes drove each decision, flags isolates unlike anything in the training data, and generates a written report whose faithfulness is automatically checked.

---

## The two datasets

They share no isolate. An isolate present in both is kept only in `ncbi`.

| | `ncbi` | `ebi` |
| --- | --- | --- |
| Source | NCBI Pathogen Detection | EMBL-EBI AMR portal (CABBAGE) |
| Isolates | 1,606 | 4,818 |
| Lineages (SNP clusters) | 1,082 | 1,275 |
| Isolates with a relative in the data | 44% | 89% |
| Largest lineage | 30 | 228 |
| Training / held out | 1,287 / 319 | 4,020 / 798 |

Both were annotated with AMRFinderPlus, so a model fitted to one can be scored on the other without translating anything. That independence is the point: a split of one download measures how a model handles a different slice of the same collection; two collections, assembled and annotated by different groups, measure whether it handles data it was not built around at all.

**They are deliberately not merged.** A model asked "which dataset did this isolate come from?" answers at **0.91 balanced accuracy** from the gene profile alone, against 0.50 for chance. A merged model could reach the shortcut of identifying the source and predicting its base rate. Filtering out the inconsistent genes does not fix it: pushing separability down to 0.655 requires dropping `gyrA_S83I` and `parC_S80I`, the two most important genes in the study.

All eight models are built in **one shared 211-gene feature space**, the union of the two datasets' frequency-filtered gene lists. Letting each dataset pick its own columns would mean a difference between two scores partly measured a difference in feature sets.

---

## Results

### Held-out performance

Each dataset scored on its own held-out lineages. Balanced accuracy; best in each row in bold.

| Dataset | Antibiotic | Naive rule | Refined rule | XGBoost | Model − rule | n |
| --- | --- | --- | --- | --- | --- | --- |
| NCBI | Meropenem | 0.759 | **0.896** | 0.870 | −0.026 | 266 |
| NCBI | Ciprofloxacin | 0.798 | 0.881 | **0.926** | **+0.045** | 271 |
| NCBI | Gentamicin | 0.726 | 0.942 | **0.946** | +0.004 | 265 |
| NCBI | TMP-SMX | 0.817 | **0.938** | 0.879 | −0.059 | 266 |
| EBI | Meropenem | 0.797 | **0.904** | 0.847 | −0.057 | 369 |
| EBI | Ciprofloxacin | 0.910 | 0.913 | **0.917** | +0.004 | 393 |
| EBI | Gentamicin | 0.781 | **0.984** | 0.981 | −0.003 | 393 |
| EBI | TMP-SMX | 0.853 | 0.683 | **0.875** | +0.191 | 377 |

Averaged over the eight models, plain accuracy is **92.7%** (87.2–97.7%) and balanced accuracy **90.5%** (84.7–98.1%). Balanced accuracy is used for every comparison in this project: on EBI meropenem, where 79% of held-out isolates are susceptible, a model that always answered "susceptible" would score 79% plain accuracy.

Gentamicin is the clearest case in the study. The model leads by 0.004 on one dataset and trails by 0.003 on the other — the same result twice, and no contribution in either direction.

### What makes leakage large

An earlier version of this work attributed the small leakage to the NCBI dataset's singletons: with 56% of its isolates having no relative, a grouped split and a random split are nearly the same thing for most of the test fold. The second dataset showed that reading was wrong.

| Dataset | Subset | Mean lineages | Mean leakage |
| --- | --- | --- | --- |
| NCBI | all isolates | 1,082 | −0.013 |
| NCBI | isolates with a relative | **165** | **−0.066** |
| EBI | all isolates | 1,275 | −0.021 |
| EBI | isolates with a relative | **333** | **−0.026** |

Over the full datasets EBI leaks more, which is what density predicts. Restricted to isolates that have a relative, the ordering reverses: NCBI leaks −0.066 and EBI −0.026, although the EBI subset is three times larger and denser. **What drives leakage is not how many isolates have relatives but how few distinct lineages remain in the training fold.** Density sets how much of the test fold is affected; lineage count sets how severe the effect is where it applies.

### What the model learned

Mean absolute SHAP value, ciprofloxacin, NCBI:

| Gene | SHAP | Type |
| --- | --- | --- |
| gyrA_S83I | 1.59 | QRDR mutation |
| parC_S80I | 1.53 | QRDR mutation |
| qnrS1 | 0.73 | PMQR |
| qnrB1 | 0.59 | PMQR |
| gyrA_S83F | 0.54 | QRDR mutation |
| blaCTX-M-15 | 0.49 | not causal for quinolones |

The top five are all causal quinolone determinants. The first non-causal gene is a cephalosporinase that travels on the same plasmids.

### The mechanism behind the refined rule

Resistance does not rise gradually with mutation count. It is a sharp threshold:

| QRDR mutations | Isolates | Resistant |
| --- | --- | --- |
| 0 | 510 | 38.4% |
| 1 | 124 | 32.3% |
| 2 | 416 | **99.3%** |
| 3 or more | 312 | **99.7%** |

One mutation leaves 86% of isolates susceptible; two leave none. Among isolates with no QRDR mutation at all, carrying a plasmid-mediated gene raises the resistance rate from **3.7%** to **69.8%**. These two tables are the whole refined rule: two QRDR mutations, **or** a PMQR gene.

### Pipeline dependence (RQ5)

EBI ran AMRFinderPlus 4.0.23 against database `4.0 2025-07-16.1`; the NCBI download is from November 2026, roughly 17 months newer. EBI's export also carries no detection-method field, so the `COMPLETE`/`POINT` filter applied to the NCBI data cannot be applied to it.

28 of the 107 genes present in at least 2% of either dataset differ five-fold or more. The carbapenemase alleles agree closely (`blaKPC-2`: 15.4% against 14.3%); the point mutations and the folate-pathway genes do not:

| Gene | NCBI | EBI |
| --- | --- | --- |
| `aac(6')-Ib-cr5` | 29% | 0.1% |
| `dfrA14` | 28% | 0.9% |
| `mrx(A)` | 27% | 0% |
| `ompK35_E42RfsTer47` | 15% | 0% |
| `gyrA_D87N` | 12% | 0.2% |
| `kdeA` | 0% | 9% |

The consequence is the TMP-SMX rule collapsing from 0.938 to 0.683. The rule requires both a `dfr` and a `sul` gene, because the drug is a combination. `sul` carriage is nearly equal in the two sources (68% against 71%); `dfr` carriage is not (69% against 34%). In the EBI data **849 isolates carry `sul` without `dfr`, and 93% of them are resistant** — the rule calls every one susceptible. In the NCBI data the same group is 89 isolates, of which only 44% are resistant, so there `sul` alone genuinely does predict susceptibility.

### Report faithfulness (RQ4)

The written report is produced by a local language model (`llama3.2:3b` via Ollama) from the structured prediction output. A fluent but wrong sentence is more dangerous than no sentence, so every report is checked automatically against the data it was given. Twenty held-out isolates, fixed seed, temperature 0:

| Measure | Result |
| --- | --- |
| Reports generated | 20 / 20 |
| Genes invented (not in the prompt) | **0%** |
| Genes listed as absent, stated as present | **10%** |
| Resistance call contradicting the model | **20%** |
| Confidence level stated | 90% |
| Disclaimer present | 95% |

**The model does not fabricate gene names.** Every gene it named had been supplied in the prompt. The serious failure is the call reversal: four of twenty reports state the opposite of the prediction they were given, in confident prose, about a prediction the system itself got right. All four were confirmed by reading the reports, which the per-isolate table now stores.

One of them is worth quoting, because of where the error sits:

> "Gentamicin is predicted to be resistant due to the presence of the aac(6')-Ib-cr5 gene, **which acts against gentamicin**."

AAC(6') enzymes act on amikacin, tobramycin and kanamycin, not gentamicin. Distinguishing them is the entire content of the refined gentamicin rule. The interpretation layer does not know the biology the rule layer encodes, and nothing in a fluent paragraph tells the reader which of the two is speaking.

Three faults were found in the check itself before this table could be reported: a negated phrase read as its opposite, a missed noun form, and — on a figure this project quotes — a measurement that was not reproducible, because generation was sampling at temperature 0.3 and two identical runs returned 30% and 40%. The thesis report has the detail.

**The layer is not suitable for unsupervised use.** That is why the interface shows the check beside every report.

---

## The application

```bash
streamlit run app/streamlit_app.py
```

The isolate list offers **held-out isolates only** — no model on the page was fitted to any of them, nor to their close relatives. Isolates with the most laboratory results are listed first, since those are the ones a prediction can be checked against.

![Overview of the application](docs/01-overview.png)

_One isolate, four antibiotics. The laboratory result sits beside the rule's call and the model's, so the reader can see which of the two was right. Here the confidence check reports no similar isolate in training at all, and the warning says what that means: the model is extrapolating and the rule is the steadier read._

Every isolate is scored by **both** datasets' models, not only the selected one. Where the two part company and the rule does not, the disagreement comes from what each model was trained on:

![The same isolate through both datasets](docs/02-comparison.png)

_Two questions are reported separately, because a single summary would hide one of them. The yellow message is "the two datasets contradict each other"; the blue one is "both models contradict the rule". On this isolate both happen, on different antibiotics._

![Per-isolate evidence](docs/03-evidence.png)

_SHAP contribution per gene for one antibiotic. Bars to the right push towards resistant, to the left towards susceptible, and absent genes contribute too: `parC_S80I (absent)` is evidence against resistance. The rule's reason, the model's probability and the laboratory result sit beside the chart._

![Generated report and faithfulness check](docs/04-report.png)

_The written report, the faithfulness check (RQ4) that scores it against the data it was given, and a PDF export of everything on the page._

Input can also be an AMRFinderPlus `.tsv` or a MicroBIGG-E download, in which case there is no laboratory column to compare against and the two models are all the reader has:

![Uploading a gene report](docs/05-upload.png)

The language-model backend is pluggable (`template`, `ollama`, `anthropic`). The template backend needs no model and always works, so the app never fails during a demo.

---

## Repository structure

```
beyond-the-resistance-catalog/
├── src/
│   ├── data.py        # loading, parsing, feature matrix, labels, lineage groups
│   ├── datasets.py    # the two dataset definitions
│   ├── rules.py       # naive and refined rule baselines, and their reasons
│   ├── models.py      # training, the shared feature space, persistence
│   ├── predict.py     # single-isolate prediction, SHAP, confidence check
│   ├── llm.py         # report generation and the faithfulness check (RQ4)
│   ├── rq4.py         # faithfulness measured over many isolates
│   ├── figures.py     # every figure in the report
│   └── report_pdf.py  # the per-isolate PDF the app exports
├── app/
│   └── streamlit_app.py
├── scripts/
│   ├── regenerate_results.py  # rebuilds every table in results/
│   ├── check_ebi_amr.py       # EBI AMR portal reconnaissance
│   ├── check_ncbi_lineage.py  # locates NCBI's SNP cluster tables
│   ├── fetch_lineages.py      # downloads BioSample → SNP cluster mappings
│   └── build_ebi_dataset.py   # builds the EBI dataset (resumable)
├── docs/
│   └── thesis-report.md / .pdf
├── tests/             # 91 tests
├── models/            # trained models, one directory per dataset
├── results/           # result tables (CSV) and figures (PNG)
└── data/              # not tracked in git; see Data below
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

Versions in `requirements.txt` are pinned rather than floating. Gradient boosting changes its tree construction between releases: the same code on xgboost 3.4.1 and 3.5.0 gives probabilities that differ by a few points and occasionally a different call. Every number in this README and in `docs/thesis-report.md` was produced with the pinned versions.

Run the test suite from the repository root:

```bash
pytest -q
```

---

## Data

Neither dataset is redistributed here. NCBI notes that Pathogen Detection accessions are **not archival**, so the exact table changes over time; downloading it yourself is the correct procedure.

**`ncbi`** — downloaded 2026-11-22, saved to `data/raw/kpneumoniae_ast_2026-11-22.tsv`:

1. Open the [NCBI Pathogen Detection Isolates Browser](https://www.ncbi.nlm.nih.gov/pathogens/isolates/)
2. Search `taxgroup_name:"Klebsiella pneumoniae" AND (AST_phenotypes:meropenem* OR AST_phenotypes:ciprofloxacin*)`
3. Under **Choose columns**, enable `AST phenotypes` (not shown by default)
4. **Download** → Data type: _Table_, Type: _Tab-delimited (.tsv)_

**`ebi`** — built by script, saved to `data/raw/kpneumoniae_ebi_2026-12-25.tsv`:

```bash
python scripts/fetch_lineages.py       # NCBI BioSample → SNP cluster table
python scripts/build_ebi_dataset.py    # EBI AMR portal → our TSV format
```

The EBI portal carries no lineage information of its own, so `fetch_lineages.py` downloads NCBI's cluster table (129,196 BioSample → cluster pairs) and `build_ebi_dataset.py` joins on BioSample. Only isolates that receive a lineage label and carry at least one gene call enter the dataset. The build is resumable: it caches into `data/raw/ebi_cache.duckdb` and retries each step, because the portal drops long connections.

---

## Reproducing the results

```bash
# 1. Train all eight models (writes to models/ncbi/ and models/ebi/)
python -c "from src.models import train_all; train_all()"

# 2. Rebuild every result table (~4 minutes)
python scripts/regenerate_results.py

# 3. Rebuild every figure
python -c "from src.figures import make_all; from src.datasets import raw_path; make_all(raw_path('ncbi'))"

# 4. Measure report faithfulness (RQ4; needs Ollama running)
python -c "from src.rq4 import measure_faithfulness, summarise; \
           print(summarise(measure_faithfulness('ncbi', n_isolates=20)))"

# 5. Launch the demo
streamlit run app/streamlit_app.py
```

Result tables written to `results/`:

| File | Contents |
| --- | --- |
| `held_out_scores.csv` | Naive rule, refined rule and model on each dataset's held-out lineages |
| `rq1_rq2_scores.csv` | Random against lineage-grouped cross-validation, every dataset and drug |
| `leakage_by_dataset.csv` | The RQ2 leakage figure per dataset |
| `rq3_feature_sets.csv` | Causal, non-causal and full feature sets |
| `lineage_density.csv` | Leakage against lineage count, isolates with a relative only |
| `decomposition.csv` | The four-stage decomposition |
| `gene_calling_comparison.csv` | Per-gene prevalence in the two sources |
| `source_separability.csv` | How identifiable the source is from the gene profile |
| `dataset_disagreement.csv` | Disagreement counts over every held-out isolate |
| `shap_importance_ciprofloxacin.csv` | Mean absolute SHAP value per gene |
| `rq4_faithfulness.csv` | Per-isolate report faithfulness checks |

Every split and every fit is seeded. The held-out split uses `seed=0`, fixed before any model was scored.

---

## Method notes

Decisions that materially affect the results, stated explicitly:

- **Deduplication.** A BioSample appearing twice (re-analysed by NCBI at a later date) is reduced to its most recent record. Without this, an identical row can land on both sides of the split.
- **Gene calls.** Only `COMPLETE` and `POINT` detections are used. `PARTIAL`, `PARTIAL_END_OF_CONTIG`, `MISTRANSLATION` and `HMM` are dropped because a fragment of a gene cannot be assumed functional. `POINT` must be kept: resistance mutations such as `gyrA_S83L` are reported under it, and dropping it would remove the entire basis of the ciprofloxacin rule. **This filter cannot be applied to the EBI export, which carries no method field** — section RQ5 measures what that costs.
- **Rare genes.** Genes seen in fewer than 10 isolates are removed. The threshold was set before modelling, not tuned afterwards.
- **Labels.** Only `R` and `S` are used. `I`, `ND`, `SDD` and `NS` are dropped, as assigning them to either class is contestable.
- **Lineage groups.** Isolates with no SNP cluster are _not_ discarded; each becomes its own group. Pooling them into one group would force unrelated isolates into the same fold; discarding them would throw away real data.
- **Carbapenemases are matched by family, not by a fixed allele list.** Any numbered allele of `blaKPC`, `blaNDM`, `blaIMP` or `blaVIM` counts, plus the OXA-48-like branch of class D. An earlier version listed the alleles that happened to be frequent in one dataset, which silently reported rare carbapenemases such as `blaKPC-4` as absent. `blaOXA-1`, `-2`, `-9` and `-10` are narrow-spectrum oxacillinases and are excluded despite the shared prefix; a bare `blaKPC` or `blaOXA` with no allele number is excluded as unresolvable.
- **Gentamicin is not "any aminoglycoside gene".** Only the AAC(3) family, ANT(2'')-Ia and the 16S rRNA methyltransferases act on it. AAC(6'), APH(3'), APH(3'')/APH(6) and AadA act on other members of the class, and counting them is what makes the naive rule fail.
- **Rules are scored on full gene sets, not on the feature matrix.** The matrix keeps only genes seen in at least ten isolates, which is a modelling decision. A rule is a biology lookup and must see every gene the isolate carries, so the evaluation calls the same function the application calls.
- **Every deployed model is trained on the full gene set, uniformly.** RQ3 shows the causal subset generalises better, but restricting meropenem to the carbapenemases would make the model look at exactly what the rule looks at, and the central comparison would answer nothing.
- **Efflux pumps.** `oqxA` / `oqxB` are intrinsic to _K. pneumoniae_ and present in nearly every isolate, so they are excluded from every rule.

---

## Limitations

- **Nothing here is new to the field.** Correcting for population structure is standard practice in bacterial GWAS. The contribution is the decomposition and its replication across two independently annotated sources, not the observation that lineage leaks.
- **No hyperparameter search.** One XGBoost configuration is used throughout, chosen once and never tuned. A tuned model might close part of the gap to the rule; this is the most serious methodological gap in the study.
- **The refined ciprofloxacin rule was designed after inspecting the data.** Its score should be read as optimistic relative to a pre-registered rule. The biology it encodes is established in the literature and was confirmed, not discovered, here.
- **The two datasets are confounded.** They differ in both their isolates and their annotation pipeline, so a difference between them cannot be attributed to one or the other.
- **One species, four antibiotics.** The conclusions should not be assumed to generalise to other organisms or drug classes.
- **AST data is submitter-reported.** NCBI performs basic quality control but does not vet the methods behind submitted susceptibility results.
- **Features are curated resistance genes, not whole genomes.** This is why the leakage measured here is smaller than that reported for k-mer-based studies — and RQ3 explains the mechanism.
- **RQ4 is a pilot.** Twenty isolates, one small local model, one prompt. With n = 20 the resolution is five percentage points, so a single report moves the figure. A frontier model would likely behave differently; that comparison is the obvious next experiment.
- **The faithfulness check is heuristic.** It matches gene names and a small set of negation and resistance phrases against the report text. It can miss a paraphrase that never names a gene, and it verifies stated facts only, not reasoning.
- **Research use only.** This tool must not be used for clinical decisions.

---

## Future work

Move beyond the curated catalogue: build the feature matrix from the pan-genome (Bakta/Prokka + Panaroo) or from k-mers, and ask whether leaving the known-gene catalogue finds genuinely new signal or merely more lineage memorisation. RQ3 gives that study a concrete, testable hypothesis — the leakage should grow roughly with the share of non-causal features.

A third dataset from a different species would separate the two things the current pair confounds, by holding the annotation pipeline fixed while the organism changes.

---

## Author

**Mehmet Açıkgöz** — Software Engineering, Adana Alparslan Türkeş Science and Technology University (ATÜ)
Final-year project, 2026–2027.

## License

MIT — see [LICENSE](LICENSE).

## Acknowledgements

Genomic and susceptibility data from the [NCBI Pathogen Detection](https://www.ncbi.nlm.nih.gov/pathogens/) project and the [EMBL-EBI AMR portal](https://www.ebi.ac.uk/). Resistance gene calls produced by [AMRFinderPlus](https://github.com/ncbi/amr).
