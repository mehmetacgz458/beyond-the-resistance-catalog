# Beyond the Resistance Catalog

**How much of genome-based antibiotic resistance prediction is actually machine learning?**

[![Python](https://img.shields.io/badge/python-3.12%2B-blue)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)
[![Tests](https://img.shields.io/badge/tests-92-blue)](tests/)
[![Datasets](https://img.shields.io/badge/isolates-6%2C424-orange)](#the-two-datasets)

Machine learning predicts antibiotic resistance from bacterial genomes with reported accuracies above 90%. This project takes that number apart on two independently assembled collections of _Klebsiella pneumoniae_ — 6,424 clinical isolates, four antibiotics, eight models — and asks which component the accuracy actually comes from.

The answer is: **mostly not the machine learning**, and the part that is has a smaller effect than the choice of baseline.

| | Mean gain in balanced accuracy | Range | Positive on |
| --- | --- | --- | --- |
| Naive rule → biology-informed rule | **+0.103** | −0.148 to +0.270 | 6 of 8 |
| Refined rule → XGBoost | +0.020 | −0.026 to +0.170 | 3 of 8 |
| Lineage-grouped → random split (leakage) | +0.002 | −0.005 to +0.009 | 5 of 8 |

→ [`results/decomposition.csv`](results/decomposition.csv) · rebuilt by `python scripts/regenerate_results.py`

---

## Contents

- [Three findings](#three-findings)
- [The application](#the-application)
- [The question](#the-question)
- [The two datasets](#the-two-datasets)
- [Results](#results)
- [Installation](#installation)
- [Reproducing the results](#reproducing-the-results)
- [Repository structure](#repository-structure)
- [Method notes](#method-notes)
- [Limitations](#limitations)
- [Citation](#citation)

---

## Three findings

**1. A rule written from published resistance mechanisms is competitive with the model.** Over eight dataset-drug pairs the model wins four, and three of those four by 0.045 or less. The machine learning term in the table above averages +0.020, and that figure rests entirely on one pair where the rule was broken by missing gene calls — excluding it, the contribution is **−0.001**.

**2. Lineage leakage is a property of the feature set, not of the model.** Restricting the model to genes with a known mechanism against the drug leaves almost no leakage; the genes without one carry nearly all of it. Replicated independently in both datasets:

| Feature set | Leakage, NCBI | Leakage, EBI | Mean grouped score |
| --- | --- | --- | --- |
| Causal only (9–25 genes) | **−0.003** | **−0.001** | 0.91 |
| Non-causal only (186–202 genes) | **−0.037** | **−0.063** | 0.83 |
| All genes (211) | −0.015 | −0.026 | 0.90 |

An order of magnitude, in two independently annotated datasets. This predicts that k-mer and pan-genome studies, which carry orders of magnitude more non-causal features, suffer far larger leakage.

**3. The same species, annotated twice by two groups, does not agree with itself.** Both collections ran AMRFinderPlus, with reference databases 17 months apart. 28 of 107 shared genes differ five-fold or more in prevalence. A rule that scores 0.938 on one source scores **0.683** on the other, because the genes it needs were not called. Across 1,117 held-out isolates, **40% receive opposite calls from the two datasets** on at least one antibiotic.

---

## The application

```bash
streamlit run app/streamlit_app.py
```

The isolate list offers **held-out isolates only** — no model on the page was fitted to any of them, nor to their close relatives. Isolates with the most laboratory results are listed first, since those are the ones a prediction can be checked against.

![Overview of the application](docs/01-overview.png)

_`SAMEA8948611`, a held-out isolate with four laboratory results. The laboratory column sits beside the rule's call and the model's, so a reader can see which of the two was right — here the model matches the laboratory on all four and the rule misses one. Genes are grouped by the antibiotic they act on, with the ones that have no known mechanism against any of the four in a row of their own: those are what finding 2 is about._

Every isolate is scored by **both** datasets' models, not only the selected one. Where the two part company and the rule does not, the disagreement comes from what each model was trained on:

![The same isolate through both datasets](docs/02-comparison.png)

_Two questions are reported separately, because one summary would hide the other. On this isolate the two datasets contradict each other on ciprofloxacin (2% against 98%) and on TMP-SMX (30% against 99%) — and the laboratory says resistant to both, so the selected model is right and the other is not._

![Per-isolate evidence](docs/03-evidence.png)

_SHAP contribution per gene. Bars to the right push towards resistant, to the left towards susceptible, and absent genes contribute too: a gene the isolate does not carry is evidence against the resistance it would confer. The rule's reason, the model's probability and the laboratory result sit beside the chart._

![Generated report and faithfulness check](docs/04-report.png)

_The written report, the automatic faithfulness check that scores it against the data it was given, and a PDF export of the whole page._

Input can also be an AMRFinderPlus `.tsv` or a MicroBIGG-E download, in which case there is no laboratory column and the two models are all a reader has:

![Uploading a gene report](docs/05-upload.png)

The language-model backend is pluggable (`template`, `ollama`, `anthropic`). The template backend needs no model and always works, so the application never fails during a demonstration.

---

## The question

Bacteria reproduce clonally, so public genome databases are full of near-identical isolates. Under a random train/test split a model can see a close relative of every test isolate during training, and then score highly by recognising the lineage rather than learning the resistance mechanism.

Five questions follow from that:

| | Question | Where |
| --- | --- | --- |
| **RQ1** | How far does a model beat a rule built from known resistance genes? | [§3.1](docs/thesis-report.md) |
| **RQ2** | How much does the score drop when same-lineage isolates are kept in the same fold? | [§3.2](docs/thesis-report.md) |
| **RQ3** | Does the model rely on genuine determinants, or on lineage-correlated markers? | [§4](docs/thesis-report.md) |
| **RQ4** | When a language model writes the result up, does it stay inside the facts? | [§7](docs/thesis-report.md) |
| **RQ5** | Do two groups annotating the same species with the same tool agree? | [§6](docs/thesis-report.md) |

The full write-up is **[`docs/thesis-report.md`](docs/thesis-report.md)** ([PDF](docs/thesis-report.pdf), 20 pages, 7 figures).

---

## The two datasets

They share no isolate. An isolate present in both is kept only in `ncbi`.

| | `ncbi` | `ebi` |
| --- | --- | --- |
| Source | NCBI Pathogen Detection | EMBL-EBI AMR portal (CABBAGE) |
| Isolates | 1,606 | 4,818 |
| Lineages (SNP clusters) | 1,082 | 1,275 |
| Isolates with a relative in the data | 44% | 89% |
| Training / held out | 1,287 / 319 | 4,020 / 798 |

Both were annotated with AMRFinderPlus, so a model fitted to one can be scored on the other without translating anything. That independence is the point: a split of one download measures how a model handles a different slice of the same collection; two collections, assembled and annotated by different groups, measure whether it handles data it was not built around at all.

**They are deliberately not merged.** A model asked "which dataset did this isolate come from?" answers at **0.91 balanced accuracy** from the gene profile alone, against 0.50 for chance. A merged model could reach the shortcut of identifying the source and predicting its base rate. Filtering out the inconsistent genes does not fix it: pushing separability down to 0.655 requires dropping `gyrA_S83I` and `parC_S80I`, the two most important genes in the study.

All eight models are built in **one shared 211-gene feature space**, the union of the two datasets' frequency-filtered gene lists, so a difference between two scores is not partly a difference in feature sets.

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

→ [`results/held_out_scores.csv`](results/held_out_scores.csv)

Averaged over the eight models, plain accuracy is **92.7%** (87.2–97.7%) and balanced accuracy **90.5%** (84.7–98.1%). The refined rule averages **89.3%** over the same eight — and **92.3%** against the model's 90.9% once the one pair with a broken rule is set aside.

Balanced accuracy is used for every comparison here: on EBI meropenem, where 79% of held-out isolates are susceptible, a model that always answered "susceptible" would score 79% plain accuracy.

### Each antibiotic separately

| Dataset | Antibiotic | Accuracy | Sensitivity | Specificity | Balanced |
| --- | --- | --- | --- | --- | --- |
| NCBI | Meropenem | 0.872 | 0.843 | 0.897 | 0.870 |
| NCBI | Ciprofloxacin | 0.934 | 0.946 | 0.906 | 0.926 |
| NCBI | Gentamicin | 0.947 | 0.922 | 0.971 | **0.946** |
| NCBI | TMP-SMX | 0.895 | 0.927 | 0.832 | 0.879 |
| EBI | Meropenem | 0.919 | **0.722** | 0.972 | 0.847 |
| EBI | Ciprofloxacin | 0.947 | 0.963 | 0.871 | 0.917 |
| EBI | Gentamicin | 0.977 | 0.968 | 0.993 | **0.980** |
| EBI | TMP-SMX | 0.926 | 0.979 | **0.771** | 0.875 |

The two error columns do not cost the same: a missed resistance means an antibiotic that will not work. **Gentamicin is the most predictable drug** and the one whose mechanism is cleanest. **Meropenem is the weakest**, and on the EBI data it reaches 0.919 accuracy while catching only 72% of resistant isolates. **TMP-SMX fails the other way**, calling a quarter of susceptible isolates resistant where the `dfr` calls are missing.

### The mechanism behind the refined rule

Resistance does not rise gradually with mutation count. It is a sharp threshold:

| QRDR mutations | Isolates | Resistant |
| --- | --- | --- |
| 0 | 510 | 38.4% |
| 1 | 124 | 32.3% |
| 2 | 416 | **99.3%** |
| 3 or more | 312 | **99.7%** |

One mutation leaves 86% of isolates susceptible; two leave none. Among isolates with no QRDR mutation at all, carrying a plasmid-mediated gene raises the resistance rate from **3.7%** to **69.8%**. These two tables are the whole refined ciprofloxacin rule: two QRDR mutations, **or** a PMQR gene.

### Report faithfulness (RQ4)

Twenty held-out isolates, `llama3.2:3b` via Ollama, fixed seed, temperature 0:

| Measure | Result |
| --- | --- |
| Genes invented (not in the prompt) | **0%** |
| Genes listed as absent, stated as present | 10% |
| Resistance call contradicting the model | **20%** |
| Confidence level stated | 90% |
| Disclaimer present | 95% |

→ [`results/rq4_faithfulness.csv`](results/rq4_faithfulness.csv), which stores the full text of every report so the rate can be checked rather than taken on trust.

**The model does not fabricate gene names.** The serious failure is the call reversal: four of twenty reports state the opposite of the prediction they were given. All four were confirmed by reading them. One is worth quoting, for where the error sits:

> "Gentamicin is predicted to be resistant due to the presence of the aac(6')-Ib-cr5 gene, **which acts against gentamicin**."

AAC(6') enzymes act on amikacin, tobramycin and kanamycin, not gentamicin. Distinguishing them is the entire content of the refined gentamicin rule. The interpretation layer does not know the biology the rule layer encodes, and nothing in a fluent paragraph tells the reader which of the two is speaking. **The layer is not suitable for unsupervised use** — which is why the interface shows the check beside every report.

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
pytest -q                     # 92 tests
```

Versions in `requirements.txt` are pinned rather than floating. Gradient boosting changes its tree construction between releases: the same code on xgboost 3.4.1 and 3.5.0 gives probabilities that differ by a few points and occasionally a different call. Every number in this README and in the report was produced with the pinned versions.

### Data

Neither dataset is redistributed here. NCBI notes that Pathogen Detection accessions are **not archival**, so the exact table changes over time; downloading it yourself is the correct procedure.

**`ncbi`** — downloaded 2026-11-22 to `data/raw/kpneumoniae_ast_2026-11-22.tsv`:

1. Open the [NCBI Pathogen Detection Isolates Browser](https://www.ncbi.nlm.nih.gov/pathogens/isolates/)
2. Search `taxgroup_name:"Klebsiella pneumoniae" AND (AST_phenotypes:meropenem* OR AST_phenotypes:ciprofloxacin*)`
3. Under **Choose columns**, enable `AST phenotypes` (not shown by default)
4. **Download** → Data type: _Table_, Type: _Tab-delimited (.tsv)_

**`ebi`** — built by script to `data/raw/kpneumoniae_ebi_2026-12-25.tsv`:

```bash
python scripts/fetch_lineages.py       # NCBI BioSample → SNP cluster table
python scripts/build_ebi_dataset.py    # EBI AMR portal → our TSV format
```

The EBI portal carries no lineage information of its own, so `fetch_lineages.py` downloads NCBI's cluster table (129,196 BioSample → cluster pairs) and `build_ebi_dataset.py` joins on BioSample. Only isolates that receive a lineage label and carry at least one gene call enter the dataset. The build is resumable: it caches into `data/raw/ebi_cache.duckdb` and retries each step, because the portal drops long connections.

---

## Reproducing the results

```bash
# 1. Train all eight models  ->  models/ncbi/, models/ebi/
python -c "from src.models import train_all; train_all()"

# 2. Rebuild every table in results/  (~4 minutes)
python scripts/regenerate_results.py

# 3. Rebuild every figure in results/figures/
python -c "from src.figures import make_all; from src.datasets import raw_path; make_all(raw_path('ncbi'))"

# 4. Measure report faithfulness (RQ4; needs Ollama running)
python -c "from src.rq4 import measure_faithfulness, summarise; \
           print(summarise(measure_faithfulness('ncbi', n_isolates=20)))"

# 5. Launch the application
streamlit run app/streamlit_app.py
```

Every split and every fit is seeded. The held-out split uses `seed=0`, fixed before any model was scored.

| File in `results/` | Produced by | Section of the report |
| --- | --- | --- |
| `held_out_scores.csv` | step 2 | 3.1, 3.5 |
| `rq1_rq2_scores.csv`, `leakage_by_dataset.csv` | step 2 | 3.2 |
| `lineage_density.csv` | step 2 | 3.3 |
| `rq3_feature_sets.csv` | step 2 | 4 |
| `decomposition.csv` | step 2 | 5 |
| `gene_calling_comparison.csv`, `source_separability.csv`, `dataset_disagreement.csv` | step 2 | 6 |
| `shap_importance_ciprofloxacin.csv` | step 2 | 4.2 |
| `rq4_faithfulness.csv` | step 4 | 7 |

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
│   ├── report_pdf.py  # the per-isolate PDF the application exports
│   └── theme.py       # the application's visual theme
├── app/streamlit_app.py
├── scripts/
│   ├── regenerate_results.py  # rebuilds every table in results/
│   ├── fetch_lineages.py      # BioSample → SNP cluster mappings
│   ├── build_ebi_dataset.py   # builds the EBI dataset (resumable)
│   ├── check_ebi_amr.py       # EBI AMR portal reconnaissance
│   ├── check_ncbi_lineage.py  # locates NCBI's SNP cluster tables
│   └── make_example_tsv.py    # rebuilds the example AMRFinderPlus inputs
├── docs/thesis-report.md      # the full write-up (+ .pdf)
├── examples/                  # worked AMRFinderPlus inputs, with provenance
├── tests/                     # 92 tests
├── models/                    # trained models, one directory per dataset
├── results/                   # result tables (CSV) and figures (PNG)
└── data/                      # not tracked; see Data above
```

---

## Method notes

Decisions that materially affect the results, stated explicitly:

- **Deduplication.** A BioSample appearing twice (re-analysed by NCBI at a later date) is reduced to its most recent record. Without this, an identical row can land on both sides of the split.
- **Gene calls.** Only `COMPLETE` and `POINT` detections are used. `PARTIAL`, `PARTIAL_END_OF_CONTIG`, `MISTRANSLATION` and `HMM` are dropped, because a fragment of a gene cannot be assumed functional. `POINT` must be kept: resistance mutations such as `gyrA_S83L` are reported under it, and dropping it would remove the entire basis of the ciprofloxacin rule. **This filter cannot be applied to the EBI export, which carries no method field** — finding 3 measures what that costs.
- **Rare genes.** Genes seen in fewer than 10 isolates are removed. The threshold was set before modelling, not tuned afterwards.
- **Labels.** Only `R` and `S` are used. `I`, `ND`, `SDD` and `NS` are dropped, as assigning them to either class is contestable.
- **Lineage groups.** Isolates with no SNP cluster are _not_ discarded; each becomes its own group. Pooling them into one group would force unrelated isolates into the same fold; discarding them would throw away real data.
- **Carbapenemases are matched by family, not by a fixed allele list.** Any numbered allele of `blaKPC`, `blaNDM`, `blaIMP` or `blaVIM` counts, plus the OXA-48-like branch of class D. An earlier version listed the alleles that happened to be frequent in one dataset, which silently reported rare carbapenemases such as `blaKPC-4` as absent. `blaOXA-1`, `-2`, `-9` and `-10` are narrow-spectrum oxacillinases and are excluded despite the shared prefix.
- **Gentamicin is not "any aminoglycoside gene".** Only the AAC(3) family, ANT(2'')-Ia and the 16S rRNA methyltransferases act on it. AAC(6'), APH(3'), APH(3'')/APH(6) and AadA act on other members of the class, and counting them is what makes the naive rule fail.
- **Rules are scored on full gene sets, not on the feature matrix.** The matrix keeps only genes seen in at least ten isolates, which is a modelling decision. A rule is a biology lookup and must see every gene the isolate carries, so the evaluation calls the same function the application calls.
- **Every deployed model is trained on the full gene set, uniformly.** Finding 2 shows the causal subset generalises better, but restricting meropenem to the carbapenemases would make the model look at exactly what the rule looks at, and the central comparison would answer nothing.
- **Efflux pumps.** `oqxA` / `oqxB` are intrinsic to _K. pneumoniae_ and present in nearly every isolate, so they are excluded from every rule.

---

## Limitations

- **Nothing here is new to the field.** Correcting for population structure is standard practice in bacterial GWAS. The contribution is the decomposition and its replication across two independently annotated sources, not the observation that lineage leaks.
- **No hyperparameter search.** One XGBoost configuration throughout, chosen once and never tuned. A tuned model might close part of the gap to the rule; this is the most serious methodological gap in the study.
- **The refined ciprofloxacin rule was designed after inspecting the data.** Its score should be read as optimistic relative to a pre-registered rule. The biology it encodes is established in the literature and was confirmed, not discovered, here.
- **The two datasets are confounded.** They differ in both their isolates and their annotation pipeline, so a difference between them cannot be attributed to one or the other.
- **The NCBI download was filtered on meropenem and ciprofloxacin results**, so gentamicin and TMP-SMX are measured there on a selected subsample: carbapenem susceptibility is tested when resistance is suspected, and those two subsets may come from a more resistant population than a laboratory would see.
- **One species, four antibiotics.** The conclusions should not be assumed to generalise to other organisms or drug classes.
- **AST data is submitter-reported.** NCBI performs basic quality control but does not vet the methods behind submitted susceptibility results.
- **Features are curated resistance genes, not whole genomes.** This is why the leakage measured here is smaller than that reported for k-mer-based studies — and finding 2 explains the mechanism.
- **RQ4 is a pilot.** Twenty isolates, one small local model, one prompt. With n = 20 the resolution is five percentage points, so a single report moves the figure.
- **The faithfulness check is heuristic.** It matches gene names and a small vocabulary of resistance, susceptibility and negation phrases against the report text. It can miss a paraphrase that names no gene, and it verifies stated facts rather than reasoning.
- **Research use only.** This tool must not be used for clinical decisions.

---

## Future work

Move beyond the curated catalogue: build the feature matrix from the pan-genome (Bakta/Prokka + Panaroo) or from k-mers, and ask whether leaving the known-gene catalogue finds genuinely new signal or merely more lineage memorisation. Finding 2 gives that study a concrete, testable hypothesis — the leakage should grow roughly with the share of non-causal features.

A third dataset from a different species would separate the two things the current pair confounds, by holding the annotation pipeline fixed while the organism changes.

---

## Citation

```bibtex
@misc{acikgoz2027beyond,
  author = {Açıkgöz, Mehmet},
  title  = {Beyond the Resistance Catalog: a lineage-leakage-aware evaluation
            of machine learning for antibiotic resistance prediction in
            Klebsiella pneumoniae},
  year   = {2027},
  note   = {Final-year project, Adana Alparslan Türkeş Science and Technology
            University},
  url    = {https://github.com/mehmetacgz458/beyond-the-resistance-catalog}
}
```

## Author

**Mehmet Açıkgöz** — Software Engineering, Adana Alparslan Türkeş Science and Technology University (ATÜ). Final-year project, 2026–2027.

## License

MIT — see [LICENSE](LICENSE).

## Acknowledgements

Genomic and susceptibility data from the [NCBI Pathogen Detection](https://www.ncbi.nlm.nih.gov/pathogens/) project and the [EMBL-EBI AMR portal](https://www.ebi.ac.uk/). Resistance gene calls produced by [AMRFinderPlus](https://github.com/ncbi/amr).
