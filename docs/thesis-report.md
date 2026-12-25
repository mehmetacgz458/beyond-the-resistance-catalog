# Beyond the Resistance Catalog

**Predicting antibiotic resistance from the genome in *Klebsiella pneumoniae*:
separating lineage leakage from baseline design**

Mehmet Açıkgöz · Adana Alparslan Türkeş Science and Technology University
Department of Software Engineering · December 2026

Code and data: `github.com/mehmetacgz458/beyond-the-resistance-catalog`

---

## Abstract

Machine learning studies that predict antibiotic resistance from genome
sequence report high scores. This work measures how much of that reported
performance is a genuine modelling contribution and how much follows from
methodological choices.

Two effects are examined. The first is **lineage leakage**: bacteria reproduce
clonally, so public databases hold many near-identical isolates, and a random
train/test split lets a model score well by recognising the lineage rather than
the resistance mechanism. The second is **baseline design**: most studies do not
measure how far a rule built from the known resistance genes would get on its
own.

1606 *K. pneumoniae* isolates from NCBI Pathogen Detection were studied across
four antibiotics — meropenem, ciprofloxacin, gentamicin and
trimethoprim-sulfamethoxazole — evaluated on a held-out set split on SNP
cluster, so that no relative of a test isolate appeared in training.

On those held-out lineages the model beat a mechanism-based rule on **one
antibiotic in four**. The rule scored 0.891, 0.876, 0.946 and 0.932 balanced
accuracy; the model scored 0.880, 0.936, 0.938 and 0.873. Only ciprofloxacin
gained from the model, by 0.060. On trimethoprim-sulfamethoxazole the model was
0.060 *below* a two-condition rule.

Lineage leakage was shown to be a property of the **feature set** rather than of
the model. Averaged across the four antibiotics, restricting the model to genes
with a known mechanism against the drug left a leakage of −0.003, while the
non-causal genes alone carried −0.034: eleven times more.

A third experiment trained separate models on geographic cohorts. Moving a model
to the other cohort cost an average of 0.059 balanced accuracy on the same
held-out isolates, and the rule outscored the transferred model in all eight
comparisons. The cause is visible in the data: `blaKPC` accounts for 75% of
carbapenemase calls inside the USA cohort and 29% outside it.

In the second stage of the project the predictions were interpreted by a local
language model and the resulting reports were checked automatically against the
data they were given. The model invented no genes (0%), but misread structured
"absent" information 30% of the time and reversed the resistance call 15% of the
time.

**Keywords:** antimicrobial resistance, lineage leakage, data leakage, gradient
boosting, explainable AI, SHAP, large language models

---

## 1. Introduction

### 1.1 Problem

Antimicrobial resistance is a major clinical problem, and predicting an
isolate's susceptibility from its genome would shorten the delay between
sampling and treatment. A substantial literature reports machine learning models
that do this with balanced accuracies above 0.90.

Two things make those numbers hard to interpret.

**Bacteria reproduce clonally.** An isolate and its descendants differ by a
handful of mutations. Public databases are assembled from outbreak
investigations and surveillance programmes, so they contain large groups of
near-identical isolates. When such a dataset is split at random, members of the
same lineage land on both sides. A model can then score well by learning which
lineage an isolate belongs to and recalling that lineage's usual phenotype,
without learning anything about resistance. The score is real; the generalisation
it implies is not.

**The baseline is rarely built with care.** Resistance to most antibiotics has
known molecular mechanisms, and a lookup table over the detected genes is a
legitimate predictor. If a study compares a model against no baseline, or
against a baseline assembled carelessly, the reported advantage is not an
advantage over what is already known.

### 1.2 Aims and research questions

**RQ1.** How does a model trained on gene presence compare with a rule built
from the published resistance mechanisms, when both are evaluated on lineages
neither has seen?

**RQ2.** How much do scores fall when cross-validation folds are grouped by
lineage rather than drawn at random?

**RQ3.** Does the leakage live in particular features? Specifically, do genes
with no mechanistic link to the drug carry lineage signal?

**RQ4.** When the structured predictions are handed to a language model for
interpretation, does the resulting text stay inside the facts it was given?

**RQ5.** Does a model trained on one cohort of isolates work on another, and
does a rule?

---

## 2. Materials and methods

### 2.1 Data source

Isolate records were downloaded from the NCBI Pathogen Detection Isolates
Browser [1] on 22 November 2026, filtered to *Klebsiella pneumoniae* with
recorded antimicrobial susceptibility testing results. Each record carries the
BioSample accession, collection location, SNP cluster assignment, the AST
phenotypes, and the resistance genes called by AMRFinderPlus [2].

AMRFinderPlus was not run in this work. The gene calls are the ones NCBI
publishes, produced by its own pipeline, which keeps the gene calling identical
across every isolate in the study.

1608 records were retrieved; two duplicate BioSamples were removed, leaving
**1606 isolates**.

### 2.2 Choice of antibiotics

Four antibiotics were selected on two criteria: enough isolates with a definite
R or S call, and a class balance far enough from the extremes for balanced
accuracy to be informative.

| Antibiotic | Isolates with R/S | Resistant |
|---|---|---|
| Meropenem | 1364 | 53% |
| Ciprofloxacin | 1362 | 70% |
| Gentamicin | 1288 | 49% |
| Trimethoprim-sulfamethoxazole | 1319 | 67% |

Candidates that were rejected: ceftriaxone (90% resistant) and ampicillin (98%
resistant) are too imbalanced to learn from, and amikacin (23%) has too few
resistant isolates.

The four cover four distinct mechanism families — beta-lactam hydrolysis, target
mutation plus plasmid protection, enzymatic aminoglycoside modification, and a
two-component folate pathway block — so the rules are not variations of one
pattern.

### 2.3 Data preparation

Gene calls were taken from the `AMR genotypes` field, which carries each gene
with its detection method. Only `COMPLETE` and `POINT` calls were kept, which is
94.6% of all calls; `PARTIAL`, `PARTIAL_END_OF_CONTIG`, `MISTRANSLATION` and
`HMM` calls were discarded as unconfirmed.

Genes present in fewer than ten isolates were dropped, reducing 594 distinct
genes to **160**. The feature matrix is binary gene presence: 1606 rows, 160
columns.

Labels were taken from the `AST phenotypes` field: `R` became 1, `S` became 0,
and `I`, `SDD` and `ND` were treated as missing. Each antibiotic was modelled on
the isolates that carry a definite call for it.

### 2.4 Lineage structure

NCBI assigns isolates to SNP clusters, groups whose genomes differ by fewer than
a set number of SNPs. This is the proxy for lineage used throughout.

610 isolates have no SNP cluster assignment. Each of these was treated as its
own group rather than pooled, because pooling them would force unrelated
isolates onto the same side of every split. This gives **1082 groups** for 1606
isolates.

The structure is uneven, and the unevenness matters for interpreting the leakage
measurements: **905 isolates (56%) have no relative in the dataset**, 701 have at
least one, 177 groups contain two or more isolates, and the largest holds 30.

### 2.5 Rule-based baselines

Two rules were written for each antibiotic. The **naive** rule is what a first
reading of the gene catalogue suggests; the **refined** rule is what the biology
actually supports. The gap between them is the quantity this study calls
baseline design.

Writing a naive rule requires care in one direction that is easy to miss. A
naive baseline that nobody would seriously propose inflates every gap the study
reports, which is the error the study exists to criticise. The first naive
meropenem rule written here — "any beta-lactamase implies resistance" — scored
0.542 balanced accuracy, because nearly every *K. pneumoniae* carries an
intrinsic `blaSHV` and the rule therefore called almost the whole dataset
resistant. It was replaced with the mistake that is actually made: counting
anything with a carbapenemase-family prefix, so that the narrow-spectrum
`blaOXA-1` is taken for the carbapenemase `blaOXA-48`. That rule scores 0.783,
and the reported gain for meropenem falls from +0.360 to +0.119.

**Meropenem.** Refined: resistance if a carbapenemase allele is present —
`blaKPC`, `blaNDM`, `blaIMP`, `blaVIM`, or one of the OXA-48-like branch
(`blaOXA-48`, `-162`, `-181`, `-204`, `-232`, `-244`, `-245`, `-484`, `-519`).
The narrow-spectrum oxacillinases `blaOXA-1`, `-2`, `-9` and `-10` are excluded
despite the shared prefix. Family-plus-allele matching is used rather than a
fixed allele list, for the reason given in section 8.

**Ciprofloxacin.** Refined: resistance if two or more QRDR point mutations
(`gyrA`, `parC`) are present, or any plasmid-mediated quinolone resistance gene
(`qnr*`, `aac(6')-Ib-cr`). A single QRDR mutation usually raises the MIC without
crossing the clinical breakpoint; resistance is built stepwise. Note that
`aac(6')-Ib-cr` counts and plain `aac(6')-Ib` does not: the *cr* variant
acquired two substitutions that let it acetylate ciprofloxacin.

**Gentamicin.** Refined: resistance if an `aac(3)` acetyltransferase or
`ant(2'')-Ia` is present, or a 16S rRNA methyltransferase (`armA`, `rmt*`,
`npmA`), which modifies the ribosomal target and defeats the whole class. The
other aminoglycoside-modifying enzymes share the naming convention but act on
different drugs: `aac(6')` on amikacin, tobramycin and kanamycin, `aph(3')` on
kanamycin, `aph(3'')`/`aph(6)` on streptomycin, `aadA` on streptomycin and
spectinomycin. The naive rule, which counts any aminoglycoside gene, raises 412
false alarms against the refined rule's 24.

**Trimethoprim-sulfamethoxazole.** Refined: resistance if both a `dfr*` gene
(trimethoprim, dihydrofolate reductase) and a `sul*` gene (sulfamethoxazole,
dihydropteroate synthase) are present. The drug is a synergistic combination, so
defeating one half leaves the other working. The data supports this: requiring
both scores 0.918, either alone 0.827.

Rules are evaluated on the raw gene sets, not on the model's feature matrix. The
≥10-isolate filter is a modelling decision, and applying it to a biology lookup
would hide rare carbapenemases such as `blaKPC-4` and report a carrier as
susceptible.

### 2.6 Models

Two model families were used. **Logistic regression** (scikit-learn [9],
`max_iter=2000`) serves as a linear reference. **XGBoost** [6] is the main model:
400 trees, maximum depth 4, learning rate 0.1.

Every deployed model is trained on the full 160-gene set, uniformly and
deliberately. The study's central comparison asks whether the model finds
anything the gene catalogue does not already contain, and that question can only
be put to a model allowed to look outside the catalogue. Restricting meropenem
to its causal genes — the carbapenemases — would make the model examine exactly
what the rule examines, and the comparison would answer nothing.

This costs a little accuracy. Grouped cross-validation inside the training set
prefers the causal subset for meropenem (0.894 against 0.882), ciprofloxacin
(tied at 0.901) and gentamicin (0.923 against 0.887). The cost is accepted
because the full set is what lets the meropenem model reach the porin
disruptions that the rule misses — the one place in this study where the model
demonstrably uses a mechanism the catalogue does not list. The causal-subset
result is not discarded; it is reported as RQ3.

### 2.7 Evaluation

**Held-out set.** 20% of isolates were held out, split on SNP cluster with
`GroupShuffleSplit`, giving 1287 training and 319 held-out isolates with no
lineage on both sides. The seed was fixed before any model was scored, so the
held-out set cannot have been selected to flatter a result. This set is the
primary evaluation and was scored once.

**Cross-validation.** Five-fold cross-validation was run in two variants:
`StratifiedKFold`, which assigns isolates to folds at random, and
`StratifiedGroupKFold`, which keeps every member of a lineage in one fold. The
difference between the two is the leakage measurement for RQ2.

**Metrics.** Balanced accuracy, the mean of sensitivity and specificity, is used
as the primary metric because it is unaffected by class imbalance and weights
both error directions equally. F1 is reported alongside; it ignores true
negatives, which matters when 70% of isolates are resistant.

### 2.8 Cohort datasets

Three datasets were defined, carved out of the same download so that gene
calling, detection categories and AST source are identical across them. A
difference between cohorts is therefore a difference in the isolates, not in how
they were processed.

| Dataset | Isolates | Groups | Mero R | Cipro R | Gent R | TMP-SMX R |
|---|---|---|---|---|---|---|
| All locations | 1606 | 1082 | 53% | 70% | 49% | 67% |
| USA | 708 | 554 | 38% | 57% | 34% | 54% |
| Outside the USA | 669 | 428 | 59% | 79% | 59% | 76% |

The 229 isolates with no recorded location belong to the global dataset only;
assigning them to "outside the USA" would label them by an absence of evidence.

Every cohort's models are built in the gene space of the full download rather
than each running its own ≥10-isolate filter. Otherwise the cohorts would have
different columns, and a difference between their scores would partly measure a
difference in feature sets.

This gives **12 models**: three datasets by four antibiotics.

### 2.9 Software

Python 3.14, pandas, NumPy, scikit-learn [9], XGBoost [6], SHAP [7][8],
matplotlib, reportlab and Streamlit. 88 unit tests cover the rules, the data
layer, the cohort split, the file reader and the faithfulness check. All results
in this report are generated from the committed code and stored as CSV files
that the figures read; no figure value is written by hand.

---

## 3. Results — RQ1 and RQ2

### 3.1 Held-out lineages

![Figure 6](../results/figures/fig6_held_out.png)

*Figure 6. Balanced accuracy on 319 held-out isolates, split on SNP cluster.*

The primary result. All four models and all rules were scored on the 319
held-out isolates, split on SNP cluster.

| Antibiotic | Naive rule | Refined rule | XGBoost | Model − rule | n |
|---|---|---|---|---|---|
| Meropenem | 0.766 | **0.891** | 0.880 | −0.011 | 265 |
| Ciprofloxacin | 0.786 | 0.876 | **0.936** | **+0.060** | 268 |
| Gentamicin | 0.728 | **0.946** | 0.938 | −0.008 | 265 |
| Trimethoprim-sulfamethoxazole | 0.818 | **0.932** | 0.873 | −0.060 | 265 |

**The model beats the rule on one antibiotic in four.** On
trimethoprim-sulfamethoxazole it is 0.060 below a rule with two conditions.

Figure 6 shows this. The error profiles differ in a way the aggregate hides: on
ciprofloxacin the refined rule misses only 3 resistant isolates out of 177 but
raises 21 false alarms, while the model raises 8 and misses 7. On
trimethoprim-sulfamethoxazole the rule raises 5 false alarms and the model 16.

### 3.2 Random against lineage-grouped cross-validation

![Figure 2](../results/figures/fig2_random_vs_grouped.png)

*Figure 2. Scores under random and lineage-grouped cross-validation, with the best rule marked.*

Cross-validation on the full dataset, as a second and independent evaluation.

| Antibiotic | Model | Random CV | Grouped CV | Leakage |
|---|---|---|---|---|
| Meropenem | LogReg | 0.899 | 0.889 | −0.010 |
| | XGBoost | 0.904 | 0.885 | −0.019 |
| Ciprofloxacin | LogReg | 0.907 | 0.902 | −0.005 |
| | XGBoost | 0.918 | 0.896 | −0.022 |
| Gentamicin | LogReg | 0.923 | 0.904 | −0.019 |
| | XGBoost | 0.921 | 0.909 | −0.012 |
| TMP-SMX | LogReg | 0.871 | 0.867 | −0.004 |
| | XGBoost | 0.883 | 0.875 | −0.008 |

Every model on every antibiotic scores lower when lineages are kept out of the
training fold. The effect is consistent and modest, between 0.004 and 0.022.

The cross-validation ranking agrees with the held-out ranking: the refined rule
beats grouped XGBoost on meropenem (0.902 against 0.885), gentamicin (0.935
against 0.909) and trimethoprim-sulfamethoxazole (0.914 against 0.875), and
loses on ciprofloxacin (0.877 against 0.896). Two independent evaluations give
the same answer.

### 3.3 Why the leakage is small, and what it would be in a denser dataset

A leakage of 0.02 is smaller than this kind of study often reports, and the
reason is in the data rather than in the method. 56% of isolates have no
relative in the dataset. For those isolates a grouped split and a random split
are the same thing, so more than half of every test fold cannot show the effect
at all.

To measure this, the analysis was repeated on the subset of isolates that do
have a relative. On ciprofloxacin, across three seeds:

| Subset | n | Groups | Random | Grouped | Leakage |
|---|---|---|---|---|---|
| All isolates | 1362 | 896 | 0.921 | 0.898 | −0.023 |
| Isolates with at least one relative | 634 | 168 | 0.942 | 0.802 | **−0.140** |

Six times larger. The leakage reported in section 3.2 is diluted by the
singletons, and a study using a denser dataset — a single outbreak
investigation, or a surveillance programme sampling the same hospitals — should
expect an effect of the second magnitude rather than the first.

---

## 4. Results — RQ3: where the leakage lives

### 4.1 The threshold structure of quinolone resistance

Before the feature experiment, one mechanism is worth establishing from the data,
because the refined ciprofloxacin rule depends on it.

| QRDR mutations | PMQR | n | Resistant |
|---|---|---|---|
| 0 | none | 242 | 4% |
| 0 | present | 268 | 70% |
| 1 | none | 92 | 14% |
| 1 | present | 32 | 84% |
| 2 or more | none | 340 | 100% |
| 2 or more | present | 388 | 99% |

![Figure 5](../results/figures/fig5_qrdr_threshold.png)

*Figure 5. Resistance rate against the number of QRDR mutations.*

Resistance is a threshold at two mutations, not a gradient (Figure 5). One
mutation leaves 86% of isolates susceptible; two leave none. A plasmid-mediated
gene lifts an isolate with no QRDR mutation from 4% to 70%. This is the
structure the refined rule encodes.

### 4.2 SHAP analysis

![Figure 4](../results/figures/fig4_shap_importance.png)

*Figure 4. Mean |SHAP| for the ciprofloxacin model, causal genes marked.*

For ciprofloxacin, the four features with the highest mean |SHAP| are
`parC_S80I` (1.69), `gyrA_S83I` (1.39), `qnrS1` (0.71) and `qnrB1` (0.57). All
four are causal. Below them the ranking fills with genes that have no mechanism
against quinolones: `sul2` (0.38), `blaCTX-M-15` (0.35) (Figure 4).

Those genes are not noise. They travel on the same plasmids and integrons as the
quinolone genes and mark the lineages that carry them. They predict, and what
they predict is ancestry.

### 4.3 Defining causality

A gene was classed as **causal** for a drug if it has a published mechanism
against that drug: carbapenemases for meropenem, QRDR mutations and PMQR genes
for ciprofloxacin, gentamicin-active enzymes and 16S methyltransferases for
gentamicin, `dfr*` and `sul*` for trimethoprim-sulfamethoxazole. The definition
comes from the literature, not from the data, and the same function supplies
both the rule and the feature set so the two cannot drift apart.

### 4.4 The feature set experiment

Each model was trained three times: on the causal genes, on the remaining genes,
and on all 160.

| Antibiotic | Feature set | n | Random | Grouped | Leakage |
|---|---|---|---|---|---|
| Meropenem | Causal only | 8 | 0.896 | 0.896 | −0.000 |
| | Non-causal only | 152 | 0.859 | 0.844 | −0.015 |
| | All genes | 160 | 0.904 | 0.885 | −0.019 |
| Ciprofloxacin | Causal only | 19 | 0.920 | 0.907 | −0.013 |
| | Non-causal only | 141 | 0.868 | 0.853 | −0.015 |
| | All genes | 160 | 0.918 | 0.896 | −0.022 |
| Gentamicin | Causal only | 8 | 0.926 | 0.930 | +0.004 |
| | Non-causal only | 152 | 0.845 | 0.763 | **−0.082** |
| | All genes | 160 | 0.921 | 0.909 | −0.012 |
| TMP-SMX | Causal only | 13 | 0.901 | 0.899 | −0.003 |
| | Non-causal only | 147 | 0.855 | 0.831 | −0.025 |
| | All genes | 160 | 0.883 | 0.875 | −0.008 |

Averaged across the four antibiotics:

| Feature set | Mean leakage | Mean grouped score |
|---|---|---|
| Causal only | **−0.003** | 0.908 |
| Non-causal only | **−0.034** | 0.823 |
| All genes | −0.015 | 0.891 |

![Figure 3](../results/figures/fig3_feature_sets.png)

*Figure 3. Leakage by feature set, for each antibiotic.*

**Non-causal genes leak eleven times as much as causal ones**, and this now holds
on four antibiotics rather than one (Figure 3).

Two readings of the middle row are worth separating. The non-causal genes score
0.823 under grouped cross-validation, well above chance, which means they do
carry some real information — co-resistance is genuine, since the genes travel
together on the same mobile elements. But their score falls by 0.034 when
relatives are separated, against 0.003 for the causal genes, so a tenth of what
they appear to know is lineage recall rather than co-resistance.

Gentamicin is the clearest case. Genes with no mechanism against gentamicin
reach 0.845 under a random split and 0.763 under a grouped one.

The practical consequence: **feature selection by biological knowledge both
raises the grouped score and nearly removes the leakage.** This also predicts
that approaches using raw genome or k-mer features, which cannot distinguish
causal from correlated signal, should leak considerably more.

---

## 5. Main finding: decomposing the apparent advantage

The stages between a naive baseline and the best-case reported score can be
separated and each measured (Figure 1).

![Figure 1](../results/figures/fig1_decomposition.png)

*Figure 1. The decomposition, one panel per antibiotic. Orange gains are negative.*

| Stage | Meropenem | Ciprofloxacin | Gentamicin | TMP-SMX |
|---|---|---|---|---|
| 1. Naive rule | 0.783 | 0.788 | 0.682 | 0.827 |
| 2. Refined rule | 0.902 | 0.877 | 0.935 | 0.914 |
| 3. XGBoost, causal genes, grouped CV | 0.896 | 0.907 | 0.930 | 0.899 |
| 4. XGBoost, causal genes, random CV | 0.896 | 0.920 | 0.926 | 0.901 |

And the gains between stages:

| Gain | Meropenem | Ciprofloxacin | Gentamicin | TMP-SMX |
|---|---|---|---|---|
| Better baseline design (1→2) | +0.119 | +0.089 | **+0.253** | +0.087 |
| Machine learning (2→3) | −0.006 | **+0.030** | −0.005 | −0.015 |
| Lineage leakage (3→4) | +0.000 | +0.013 | −0.004 | +0.002 |

**Baseline design is the largest term on every antibiotic**, by between 0.087 and
0.253. The machine learning term is positive on one of the four.

These gains are deliberately not summarised as a single percentage split. A
percentage decomposition of a total gain only means anything when every stage
contributes something positive, and on three of these four drugs the machine
learning stage subtracts. Averaging across drugs would also let gentamicin's very
large baseline gap speak for the other three. For ciprofloxacin, where all three
stages are positive, the split of the 0.132 total is 67% baseline design, 23%
machine learning and 10% lineage leakage.

The practical reading is that a study reporting 0.92 for a model, against no
baseline and with a random split, is reporting a number of which most is
reproducible by a lookup table over the known resistance genes.

---

## 6. Results — RQ5: moving a model between cohorts

Lineage leakage is the small-scale version of a larger effect. If a model can
learn a lineage, it can learn a population.

Each cohort's model was scored on the other cohort's held-out isolates. Both
models in each row are scored on the same isolates, so the gap between them is a
difference in training data and nothing else.

| Antibiotic | Test cohort | Own model | Other cohort's model | Drop | Refined rule | n |
|---|---|---|---|---|---|---|
| Meropenem | USA | 0.833 | 0.715 | **−0.119** | 0.853 | 107 |
| Meropenem | non-USA | 0.885 | 0.744 | **−0.141** | 0.902 | 129 |
| Ciprofloxacin | USA | 0.934 | 0.867 | −0.067 | 0.912 | 119 |
| Ciprofloxacin | non-USA | 0.887 | 0.812 | −0.075 | 0.962 | 131 |
| Gentamicin | USA | 0.875 | 0.835 | −0.040 | 0.957 | 95 |
| Gentamicin | non-USA | 0.890 | 0.890 | +0.000 | 0.956 | 136 |
| TMP-SMX | USA | 0.942 | 0.915 | −0.027 | 0.968 | 120 |
| TMP-SMX | non-USA | 0.786 | 0.782 | −0.004 | 0.934 | 129 |

![Figure 7](../results/figures/fig7_cross_cohort.png)

*Figure 7. The same held-out isolates scored by the home model, the other cohort's model, and the rule.*

The mean transfer cost is **−0.059**. The rule outscores the transferred model in
**all eight** comparisons, and outscores even the home-cohort model in seven
(Figure 7).

The rule does not drop because it has no cohort to be attached to. It was written
from the mechanism rather than fitted to a sample, so moving it costs nothing.

### 6.1 Why meropenem transfers worst

The mechanism of the failure is visible in the gene distributions.

| Carbapenemase family | USA | Outside the USA |
|---|---|---|
| `blaKPC` | **75%** | 29% |
| `blaNDM` | 9% | **38%** |
| OXA-48-like | 16% | 32% |
| `blaVIM` | 0% | 1% |
| `blaIMP` | 0% | 0% |

A model trained on USA isolates sees `blaKPC` in three quarters of its resistant
examples and weights it accordingly. Moved to data where `blaNDM` and
`blaOXA-48` dominate, it underperforms, because it never had enough examples to
learn to weight those families. The rule recognises all five families equally,
because it was not learned from a sample at all.

Gentamicin transfers best, and the same table explains it: `aac(3)-IIe` is the
most common gentamicin-active enzyme in both cohorts, so the dominant signal is
shared. The cohort-specific genes are the rarer ones — `rmtB1` appears in 1 USA
isolate and 34 outside it, `aac(3)-IVa` in 28 and 8.

**This is the generalisation of the lineage-leakage result.** The same mechanism
that lets a model recognise a lineage within a dataset lets it learn one
population's resistance gene distribution and carry that distribution as a hidden
assumption. The remedy is the same: features chosen for mechanism rather than
correlation.

---

## 7. Results — RQ4: faithfulness of the language model report

Twenty isolates were passed through the language model layer and the generated
reports were checked automatically against the structured input.

| Measure | Result |
|---|---|
| Reports generated | 20 / 20 |
| Genes invented (not in the prompt) | **0%** |
| Genes listed as absent, stated as present | **30%** |
| Resistance call contradicting the model | **15%** |
| Confidence level stated | 90% |
| Disclaimer present | 90% |
| Mean genes mentioned | 4.4 |

The model does not fabricate gene names. Its failure mode is different and
narrower: the prompt lists the top SHAP features with a `present: 0` or
`present: 1` flag, and 30% of reports read a `present: 0` entry as a gene the
isolate carries. This is a misreading of structured negation, not invention.

The 15% call-reversal rate is the more serious error for a clinical-adjacent
tool. **The layer is not suitable for unsupervised use**, which is why the
interface displays the check beside every report.

Two corrections were made to the measuring instrument during this work, and both
are described in section 8, because a check that silently passes is worse than no
check.

---

## 8. Errors found during development

An example of the methodological error this study criticises was found in its own
code.

**The carbapenemase list.** The meropenem rule initially used a fixed list of
eight alleles, derived from the genes present in at least ten isolates. But the
frequency filter is a modelling decision, and there is no justification for
applying it to a biological lookup. Eighteen carbapenemase genes fell outside the
list, including `blaKPC-4`, `blaOXA-204`, `blaVIM-1` and `blaNDM-4`. The rule was
rewritten to match at family level and to be evaluated on the full gene sets. The
meropenem rule's score rose from 0.897/0.896 to 0.906/0.902, which strengthened
the RQ1 result rather than weakening it.

**Reading the gene report.** When the application's upload path was tested with a
real MicroBIGG-E download, it read 53 genes from a 54-row file instead of 29.
MicroBIGG-E output contains stress response and virulence elements alongside
resistance genes. The reader was corrected to filter on element type and to
recognise the several column spellings NCBI uses.

**The hallucination metric.** The first RQ4 measurement reported 45%
hallucination. Inspection showed every flagged gene was a `top_features` entry
sent with `present: 0` that the report had correctly described as absent — the
measurement was counting accurate reporting as invention. The metric was split
three ways (invented, absent-stated-as-present, absent-correctly-negated), and
the corrected figures are those in section 7.

**The call-mismatch check.** The same check looked for sentences about a drug by
searching for its canonical name. A report writing "TMP-SMX will be effective"
matched no sentence and was scored as faithful. An alias table was added, along
with an explicit report of any antibiotic the text never discusses, since a
report that silently drops a drug previously passed.

**The confidence reference set.** The similarity check compared an uploaded
isolate against every isolate in the dataset, including the held-out ones. A
held-out isolate therefore matched itself and was reported as having a similar
isolate in training. The reference set now holds training isolates only.

**The naive meropenem rule.** Described in section 2.5. The first version was a
strawman and was replaced.

Regression tests were added for all of these.

---

## 9. Limitations

**Data and evaluation.** 56% of isolates have no relative in the dataset, so the
headline leakage measurement is diluted; section 3.3 quantifies this. SNP cluster
is a proxy for lineage. The refined ciprofloxacin rule was designed after
examining the data, although the other three were written from the literature
before being scored. No hyperparameter search was performed; the XGBoost settings
are defaults chosen in advance and applied to every antibiotic and cohort.

**Cohort comparison.** The geographic cohorts differ in more than geography:
sampling intensity, hospital type and collection date are confounded with
location, and the USA cohort has 1.28 isolates per group against 1.56 outside it.
The transfer result shows that something about the cohort travels with the model;
the gene distribution table makes the resistance gene composition the most likely
candidate, but it is not a controlled comparison.

**Model.** The input is gene presence alone; copy number, expression level and
mutations outside the catalogue are not represented. Porin disruption is split
across 120 distinct variants, of which 108 fall below the frequency threshold, so
20% of isolates carrying a porin disruption are invisible to the model. The
meropenem model was observed to weight `ble` five times more heavily than
`blaNDM-1`, although the two genes co-occur in 235 of 236 isolates: `ble` is one
feature covering all of them, while `blaNDM` is split across six alleles.

**Antibiotic selection.** The gentamicin and trimethoprim-sulfamethoxazole labels
come from a download that was filtered on the availability of meropenem and
ciprofloxacin results, so those two are measured on a selected subsample rather
than on an independently drawn one.

**Language model layer.** The measurement covers 20 isolates and one local model.
The checking function is heuristic: it searches the text for gene names and a
limited set of phrasings, so it can miss indirect statements and only verifies
what is explicitly asserted.

**Scope.** AMRFinderPlus was not run in this work; NCBI's published output was
used. The study covers one species. Cross-species transfer was not tested, and
the cross-cohort result suggests it would be substantially harder than the
cross-cohort case.

**This is a research tool and must not be used for clinical decision support.**

---

## 10. Conclusion and future work

This study shows that the reported advantage of machine learning in genome-based
resistance prediction can be separated into components and that each component
can be measured.

On four antibiotics evaluated on held-out lineages, a rule written from published
resistance mechanisms beat a gradient-boosted model on three. Baseline design was
the largest term in the decomposition on every antibiotic, by between 0.087 and
0.253; the machine learning term was positive on one.

Lineage leakage was shown to be a property of the feature set rather than of the
model. Feature selection by biological knowledge both raises the grouped score
and nearly removes the leakage, and the effect is eleven-fold between causal and
non-causal genes.

The same effect was demonstrated at the scale of populations rather than
lineages. A model moved to a different geographic cohort loses 0.059 balanced
accuracy on average and is beaten by the rule in every comparison, and the cause
is traceable to which carbapenemase families circulate where.

The language model layer was measured and found unsuitable for unsupervised use.

**Future work.** Assembly accession numbers are available for 1334 isolates in
the dataset. Working with pan-genome or k-mer features would test whether the
signal outside the catalogue is a genuine contribution or further lineage recall;
section 4.4 predicts the latter. A second hypothesis is that aggregating
allele-level features to the mechanism level — a single "porin disruption" or
"NDM family" feature — would both reduce leakage and raise performance. Third,
the cross-cohort experiment should be repeated across species, where the gene
distributions differ more than they do between geographic cohorts of one species.

---

## References

1. NCBI Pathogen Detection Isolates Browser.
   https://www.ncbi.nlm.nih.gov/pathogens/isolates/
2. NCBI AMRFinderPlus.
   https://www.ncbi.nlm.nih.gov/pathogens/antimicrobial-resistance/AMRFinder
3. NCBI MicroBIGG-E. https://www.ncbi.nlm.nih.gov/pathogens/microbigge
4. Wong, J. L. C. et al. (2019). OmpK36-mediated carbapenem resistance
   attenuates ST258 *Klebsiella pneumoniae* in vivo. *Nature Communications*,
   10, 3957. https://www.nature.com/articles/s41467-019-11756-y
5. David, S. et al. (2022). Widespread emergence of OmpK36 loop 3 insertions
   among multidrug-resistant clones of *Klebsiella pneumoniae*. *PLOS Pathogens*,
   18(7), e1010334. https://pmc.ncbi.nlm.nih.gov/articles/PMC9302836
6. Chen, T. and Guestrin, C. (2016). XGBoost: A Scalable Tree Boosting System.
   *KDD '16*.
7. Lundberg, S. M. and Lee, S.-I. (2017). A Unified Approach to Interpreting
   Model Predictions. *NeurIPS '17*.
8. Lundberg, S. M. et al. (2020). From local explanations to global
   understanding with explainable AI for trees. *Nature Machine Intelligence*,
   2, 56–67.
9. Pedregosa, F. et al. (2011). Scikit-learn: Machine Learning in Python.
   *JMLR*, 12, 2825–2830.
