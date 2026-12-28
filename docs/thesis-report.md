# Beyond the Resistance Catalog

**Predicting antibiotic resistance from the genome in *Klebsiella pneumoniae*:
separating lineage leakage, baseline design and gene calling**

Mehmet Açıkgöz · Adana Alparslan Türkeş Science and Technology University
Department of Software Engineering · December 2026

Code and data: `github.com/mehmetacgz458/beyond-the-resistance-catalog`

---

## Abstract

Machine learning studies that predict antibiotic resistance from genome
sequence report high scores. This work measures how much of that reported
performance is a genuine modelling contribution and how much follows from
methodological choices.

Three effects are examined. **Lineage leakage**: bacteria reproduce clonally,
so public databases hold many near-identical isolates, and a random train/test
split lets a model score well by recognising the lineage rather than the
resistance mechanism. **Baseline design**: most studies do not measure how far
a rule built from the known resistance genes would get on its own. **Gene
calling**: the genotype a model reads is itself the output of a pipeline, and
two groups running the same tool do not produce the same genotype.

Two independently assembled datasets of *K. pneumoniae* were used — 1606
isolates from NCBI Pathogen Detection and 4818 from the EMBL-EBI AMR portal,
with no isolate in both — across four antibiotics: meropenem, ciprofloxacin,
gentamicin and trimethoprim-sulfamethoxazole. Each was evaluated on its own
held-out set, split on SNP cluster so that no relative of a test isolate
appeared in training.

On those held-out lineages a gradient-boosted model beat a mechanism-based
rule on **four of eight dataset-drug pairs**, three of them by margins of 0.045
or less. Decomposing the gap between a naive baseline and the model's best
case, **baseline design contributed +0.103 balanced accuracy on average and
machine learning +0.020** — and that +0.020 rests entirely on one pair where
the rule was broken by missing gene calls. Excluding it, the machine learning
contribution is **−0.001**.

Lineage leakage was shown to be a property of the **feature set**. Averaged
over four antibiotics, restricting a model to genes with a published mechanism
against the drug left a leakage of −0.003 in the NCBI data and −0.001 in the
EBI data; the non-causal genes alone carried −0.037 and −0.063. The effect
replicates in two independently collected datasets.

Comparing the two sources produced a result neither could give alone. 28 of
107 common genes differ five-fold or more in prevalence between them, both
having run AMRFinderPlus with reference databases 17 months apart. The
trimethoprim-sulfamethoxazole rule scores 0.938 on one source and **0.683** on
the other, not because the biology differs but because one source calls few
`dfr` genes. Across 1117 held-out isolates, **40% receive opposite calls from
the two datasets** on at least one antibiotic.

**Keywords:** antimicrobial resistance, lineage leakage, data leakage, gradient
boosting, explainable AI, SHAP, reproducibility, large language models

---

## 1. Introduction

### 1.1 Problem

Antimicrobial resistance is a major clinical problem, and predicting an
isolate's susceptibility from its genome would shorten the delay between
sampling and treatment. A substantial literature reports machine learning
models that do this with balanced accuracies above 0.90.

Three things make those numbers hard to interpret.

**Bacteria reproduce clonally.** An isolate and its descendants differ by a
handful of mutations. Public databases are assembled from outbreak
investigations and surveillance programmes, so they contain large groups of
near-identical isolates. When such a dataset is split at random, members of the
same lineage land on both sides, and a model can score well by learning which
lineage an isolate belongs to and recalling that lineage's usual phenotype. The
score is real; the generalisation it implies is not.

**The baseline is rarely built with care.** Resistance to most antibiotics has
known molecular mechanisms, and a lookup table over the detected genes is a
legitimate predictor. If a study compares a model against no baseline, or
against one assembled carelessly, the reported advantage is not an advantage
over what is already known.

**The genotype is itself a prediction.** A gene is "present" because an
assembler reconstructed a contig and a classifier matched it to a reference
database. Both steps have versions, parameters and failure modes. A study that
treats the gene list as ground truth inherits those choices without recording
them.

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

**RQ5.** Do the answers hold on a second dataset of the same species, collected
and processed by a different group?

---

## 2. Materials and methods

### 2.1 Data sources

**NCBI.** Isolate records were downloaded from the NCBI Pathogen Detection
Isolates Browser [1] on 22 November 2026, filtered to *Klebsiella pneumoniae*
with recorded antimicrobial susceptibility testing results. Each record carries
the BioSample accession, SNP cluster assignment, AST phenotypes, and the
resistance genes called by AMRFinderPlus [2]. 1608 records were retrieved; two
duplicate BioSamples were removed, leaving **1606 isolates**.

**EBI.** The EMBL-EBI AMR portal [10] publishes the CABBAGE collection: genomes
re-assembled by EBI with Shovill and re-annotated with their own AMRFinderPlus
run (version 4.0.23, reference database 4.0 2025-07-16.1). Of its 10250
*K. pneumoniae* isolates, 1033 are also in the NCBI set and were removed, and
of the remainder 5587 carry an NCBI SNP cluster assignment, of which 4818 have
at least one resistance gene called. Those **4818 isolates** form the second
dataset.

AMRFinderPlus was not run in this work; both datasets use gene calls published
by the group that assembled the genomes. That is the point of using two: the
difference between them is a difference in pipelines, which section 6 measures.

### 2.2 The two datasets

| | NCBI | EBI |
|---|---|---|
| Isolates | 1606 | 4818 |
| Lineages (SNP clusters) | 1082 | 1275 |
| Isolates with no relative | 905 (56%) | 548 (11%) |
| Training / held out | 1287 / 319 | 4020 / 798 |
| Meropenem | 1364 (53% R) | 2191 (35% R) |
| Ciprofloxacin | 1362 (70% R) | 2302 (83% R) |
| Gentamicin | 1288 (49% R) | 2287 (44% R) |
| Trimethoprim-sulfamethoxazole | 1319 (67% R) | 2239 (77% R) |

The two share no isolate — a unit test enforces this, because an isolate in
both would sit in one dataset's training set and the other's held-out set. They
share all four antibiotics, which is what makes them comparable, and they share
the gene naming vocabulary, because both ran AMRFinderPlus.

They were deliberately **not merged**. A gradient-boosted model can tell which
dataset an isolate came from with 0.91 balanced accuracy under lineage-grouped
cross-validation, using gene presence alone. Since the two differ in resistance
prevalence — meropenem 53% against 35% — a model trained on the pool could
identify the source and fall back on its base rate, which is the same shortcut
as lineage memorisation one level up. Removing the genes that give the source
away does not fix it: at a threshold strict enough to bring separability down
to 0.655, `gyrA_S83I` and `parC_S80I` are among the genes removed, and those
are the two most important ciprofloxacin features in the study. Prevalence
differs both because pipelines differ and because populations differ, and a
prevalence filter cannot tell the two apart.

### 2.3 Choice of antibiotics

Four antibiotics were selected on two criteria: enough isolates with a definite
R or S call in both datasets, and a class balance far enough from the extremes
for balanced accuracy to be informative. Candidates rejected on the NCBI data:
ceftriaxone (90% resistant) and ampicillin (98%) are too imbalanced, amikacin
(23%) has too few resistant isolates.

The four cover four distinct mechanism families — beta-lactam hydrolysis,
target mutation plus plasmid protection, enzymatic aminoglycoside modification,
and a two-component folate pathway block — so the rules are not variations of
one pattern.

### 2.4 Data preparation

Gene calls were taken from the genotype field of each source. In the NCBI data
each call carries a detection method and only `COMPLETE` and `POINT` calls were
kept, which is 94.6% of all calls; `PARTIAL`, `PARTIAL_END_OF_CONTIG`,
`MISTRANSLATION` and `HMM` calls were discarded as unconfirmed. **The EBI export
carries no detection-method field, so that filter could not be applied there.**
This is a real difference between the two datasets and is revisited in
section 6.

Genes present in fewer than ten isolates in both datasets were dropped, leaving
a shared feature space of **211 genes**. The space is defined over both
datasets rather than one: the EBI data carries `blaIMP-1`, `blaVIM-1` and
`blaOXA-245`, which the rules recognise as carbapenemases but which fall below
the threshold in the NCBI data. A model that cannot see a gene its own baseline
can see is not being compared fairly.

Labels: `R` became 1, `S` became 0, and `I`, `SDD`, `NS` and not-determined were
treated as missing.

### 2.5 Lineage structure

NCBI assigns isolates to SNP clusters, groups whose genomes differ by fewer
than a set number of SNPs [3]. This is the proxy for lineage used throughout,
for both datasets: the EBI portal publishes no lineage information of its own,
so its isolates were matched by BioSample accession to NCBI's published cluster
table.

Isolates with no cluster assignment were treated as their own group rather than
pooled, because pooling them would force unrelated isolates onto the same side
of every split.

The two datasets differ sharply in density: 56% of NCBI isolates have no
relative in the data against 11% of EBI isolates. Section 3.3 uses that
difference.

### 2.6 Rule-based baselines

Two rules were written for each antibiotic. The **naive** rule is what a first
reading of the gene catalogue suggests; the **refined** rule is what the biology
supports. The gap between them is the quantity this study calls baseline design.

Writing a naive rule requires care in one direction that is easy to miss. A
naive baseline nobody would actually propose inflates every gap the study
reports, which is the error the study exists to criticise. The first naive
meropenem rule written here — "any beta-lactamase implies resistance" — scored
0.542, because nearly every *K. pneumoniae* carries an intrinsic `blaSHV` and
the rule therefore called almost the whole dataset resistant. It was replaced
with the mistake that is actually made: counting anything with a
carbapenemase-family prefix, so that the narrow-spectrum `blaOXA-1` is taken for
the carbapenemase `blaOXA-48`. That rule scores 0.783, and the reported gain for
meropenem falls from +0.360 to +0.119.

**Meropenem.** Resistance if a carbapenemase allele is present — `blaKPC`,
`blaNDM`, `blaIMP`, `blaVIM`, or the OXA-48-like branch (`blaOXA-48`, `-162`,
`-181`, `-204`, `-232`, `-244`, `-245`, `-484`, `-519`). The narrow-spectrum
oxacillinases `blaOXA-1`, `-2`, `-9`, `-10` are excluded despite the shared
prefix. Family-plus-allele matching is used rather than a fixed allele list, for
the reason given in section 8.

**Ciprofloxacin.** Resistance if two or more QRDR point mutations (`gyrA`,
`parC`) are present, or any plasmid-mediated quinolone resistance gene (`qnr*`,
`aac(6')-Ib-cr`). A single QRDR mutation usually raises the MIC without crossing
the clinical breakpoint; resistance is built stepwise. `aac(6')-Ib-cr` counts
and plain `aac(6')-Ib` does not: the *cr* variant acquired two substitutions
that let it acetylate ciprofloxacin.

**Gentamicin.** Resistance if an `aac(3)` acetyltransferase or `ant(2'')-Ia` is
present, or a 16S rRNA methyltransferase (`armA`, `rmt*`, `npmA`), which
modifies the ribosomal target and defeats the whole class. The other
aminoglycoside-modifying enzymes share the naming convention but act on
different drugs: `aac(6')` on amikacin, tobramycin and kanamycin, `aph(3')` on
kanamycin, `aph(3'')`/`aph(6)` on streptomycin, `aadA` on streptomycin and
spectinomycin. The naive rule, which counts any aminoglycoside gene, raises 412
false alarms against the refined rule's 24.

**Trimethoprim-sulfamethoxazole.** Resistance if both a `dfr*` gene
(trimethoprim, dihydrofolate reductase) and a `sul*` gene (sulfamethoxazole,
dihydropteroate synthase) are present. The drug is a synergistic combination, so
defeating one half leaves the other working. In the NCBI data, isolates with
both are 97% resistant and isolates with one are 36–44%.

Rules are evaluated on the raw gene sets, not on the model's feature matrix. The
≥10-isolate filter is a modelling decision, and applying it to a biology lookup
would hide rare carbapenemases such as `blaKPC-4` and report a carrier as
susceptible.

### 2.7 Models

**Logistic regression** (scikit-learn [9], `max_iter=2000`) serves as a linear
reference. **XGBoost** [6] is the main model: 400 trees, maximum depth 4,
learning rate 0.1. Every deployed model is trained on the full 211-gene set,
uniformly: the study's central comparison asks whether the model finds anything
the gene catalogue does not already contain, and that question can only be put
to a model allowed to look outside the catalogue.

No hyperparameter search was performed. The settings were chosen in advance and
applied to every antibiotic and dataset; section 9 treats this as a limitation.

### 2.8 Evaluation

**Held-out set.** 20% of each dataset's isolates were held out, split on SNP
cluster with `GroupShuffleSplit`, so that no lineage appears on both sides. The
seed was fixed before any model was scored, so the held-out set cannot have been
selected to flatter a result. Each set was scored once.

**Cross-validation.** Five-fold cross-validation in two variants:
`StratifiedKFold`, which assigns isolates to folds at random, and
`StratifiedGroupKFold`, which keeps every member of a lineage in one fold. The
difference between the two is the leakage measurement for RQ2.

**Metrics.** Balanced accuracy, the mean of sensitivity and specificity, is the
primary metric: it is unaffected by class imbalance and weights both error
directions equally. Plain accuracy is reported alongside in section 3.4,
because it is what a reader expects and because the gap between the two is
itself informative.

### 2.9 Software and reproducibility

Python 3.14, pandas, NumPy, scikit-learn [9], XGBoost [6], SHAP [7][8],
matplotlib, DuckDB, reportlab and Streamlit. **Versions are pinned** in
`requirements.txt`: gradient boosting changes its tree construction between
releases, and the same code on xgboost 3.4.1 and 3.5.0 gives probabilities that
differ by several points and occasionally a different call.

86 unit tests cover the rules, the data layer, the lineage split, the file
reader, the disjointness of the two datasets and the faithfulness check. Every
table in this report is written by `scripts/regenerate_results.py` and read from
`results/` by the figure code; no value here is typed by hand.

---

## 3. Results — RQ1 and RQ2

### 3.1 Held-out lineages

The primary result. Every rule and model scored on its dataset's held-out
isolates, split on SNP cluster.

![Figure 6](../results/figures/fig6_held_out.png)

*Figure 6. Balanced accuracy on held-out isolates: 319 for NCBI, 798 for EBI.*

| Dataset | Antibiotic | Naive rule | Refined rule | XGBoost | Model − rule | n |
|---|---|---|---|---|---|---|
| NCBI | Meropenem | 0.759 | **0.896** | 0.870 | −0.026 | 266 |
| NCBI | Ciprofloxacin | 0.798 | 0.881 | **0.926** | **+0.045** | 271 |
| NCBI | Gentamicin | 0.726 | 0.942 | **0.946** | +0.004 | 265 |
| NCBI | TMP-SMX | 0.817 | **0.938** | 0.879 | −0.059 | 266 |
| EBI | Meropenem | 0.797 | **0.904** | 0.847 | −0.057 | 369 |
| EBI | Ciprofloxacin | 0.910 | 0.913 | **0.917** | +0.004 | 393 |
| EBI | Gentamicin | 0.781 | **0.984** | 0.981 | −0.003 | 393 |
| EBI | TMP-SMX | 0.853 | 0.683 | **0.875** | +0.191 | 377 |

**The model beats the rule on four of eight pairs**, and three of those four
margins are negligible (+0.045, +0.004, +0.004) — the last two are smaller than
the run-to-run variation of the fit. The fourth, +0.191, is not a modelling
success: section 6 shows the EBI trimethoprim-sulfamethoxazole rule is broken by
missing gene calls rather than outperformed. Gentamicin illustrates how little
is at stake in the sign: the model leads by 0.004 on NCBI and trails by 0.003 on
EBI, which is the same result twice.

The error profiles differ in ways the aggregate hides. On EBI meropenem the
model reaches 91.9% plain accuracy but only 72.2% sensitivity: it misses more
than one in four resistant isolates, in a dataset where 79% are susceptible and
a model that always said "susceptible" would score 79% plain accuracy.

### 3.2 Random against lineage-grouped cross-validation

![Figure 2](../results/figures/fig2_random_vs_grouped.png)

*Figure 2. XGBoost under random and lineage-grouped cross-validation, with the
refined rule marked.*

| Dataset | Antibiotic | Random CV | Grouped CV | Leakage | Refined rule |
|---|---|---|---|---|---|
| NCBI | Meropenem | 0.904 | 0.885 | −0.019 | 0.902 |
| NCBI | Ciprofloxacin | 0.917 | 0.903 | −0.014 | 0.877 |
| NCBI | Gentamicin | 0.923 | 0.913 | −0.010 | 0.935 |
| NCBI | TMP-SMX | 0.884 | 0.875 | −0.009 | 0.914 |
| EBI | Meropenem | 0.946 | 0.938 | −0.008 | 0.951 |
| EBI | Ciprofloxacin | 0.946 | 0.908 | −0.039 | 0.896 |
| EBI | Gentamicin | 0.958 | 0.957 | −0.001 | 0.954 |
| EBI | TMP-SMX | 0.909 | 0.874 | −0.035 | 0.701 |

Every model on every antibiotic in both datasets scores lower when lineages are
kept out of the training fold. The effect is consistent and modest, between
0.001 and 0.039. Cross-validation and the held-out evaluation agree on the
ranking, which is two independent measurements giving the same answer.

### 3.3 What makes leakage large

A leakage of 0.02 is smaller than this kind of study often reports. An earlier
version of this work attributed that to the NCBI dataset's singletons: with 56%
of its isolates having no relative at all, a grouped split and a random split
are nearly the same thing for most of the test fold. On the subset of NCBI
isolates that *do* have a relative the leakage was several times larger, and
the conclusion drawn was that a denser dataset should expect the larger figure.

**The second dataset shows that conclusion was wrong.** The EBI data is denser
by exactly the measure in question — 89% of its isolates have a relative,
against 44% for NCBI — and once density is held fixed it leaks less than half
as much:

| Dataset | Subset | Mean lineages | Mean leakage |
|---|---|---|---|
| NCBI | all isolates | 1082 | −0.013 |
| NCBI | isolates with a relative | **165** | **−0.060** |
| EBI | all isolates | 1275 | −0.021 |
| EBI | isolates with a relative | **333** | **−0.026** |

(Mean over the four antibiotics; per-antibiotic values in
`results/lineage_density.csv`.)

Read the two halves of the table in order. Over the full datasets EBI leaks
*more* (−0.021 against −0.013), which is what density predicts. Restricted to
isolates that have a relative, the ordering reverses and the gap widens: NCBI
leaks −0.060 and EBI −0.026, although the EBI subset is three times larger and
denser. The one quantity that moves with the leakage in both halves is the
number of distinct lineages: **what drives leakage is not how many isolates
have relatives but how few distinct lineages remain in the training fold.**
With 165 lineages, five-fold grouped cross-validation removes a large share of
the population's diversity from every fold and the model must generalise from a
much narrower sample; with 333 it does not.

Density sets how much of the test fold is affected at all; lineage count sets
how severe the effect is where it applies. The earlier reading conflated the
two, and only a second dataset could separate them.

### 3.4 Accuracy against balanced accuracy

Averaged over the eight models, plain accuracy is **92.7%** (87.2–97.7%) and
balanced accuracy **90.5%** (84.7–98.1%). The gap matters: on EBI meropenem,
where 79% of held-out isolates are susceptible, plain accuracy is 91.9% and
balanced accuracy 84.7%, and a model predicting "susceptible" for everything
would already score 79%.
Plain accuracy is reported here because readers expect it, but every comparison
in this report uses balanced accuracy.

---

### 3.5 Each antibiotic separately

The averages hide that the four antibiotics are not equally predictable, and
that the two models fail in opposite directions on the same drug. Held-out
isolates, the deployed model:

| Dataset | Antibiotic | n | Resistant | Accuracy | Sensitivity | Specificity | Balanced |
|---|---|---|---|---|---|---|---|
| NCBI | Meropenem | 266 | 46% | 0.872 | 0.843 | 0.897 | 0.870 |
| NCBI | Ciprofloxacin | 271 | 69% | 0.934 | 0.946 | 0.906 | 0.926 |
| NCBI | Gentamicin | 265 | 48% | 0.947 | 0.922 | 0.971 | **0.946** |
| NCBI | TMP-SMX | 266 | 67% | 0.895 | 0.927 | 0.832 | 0.879 |
| EBI | Meropenem | 369 | 21% | 0.919 | **0.722** | 0.972 | 0.847 |
| EBI | Ciprofloxacin | 393 | 82% | 0.947 | 0.963 | 0.871 | 0.917 |
| EBI | Gentamicin | 393 | 63% | 0.977 | 0.968 | 0.993 | **0.980** |
| EBI | TMP-SMX | 377 | 75% | 0.926 | 0.979 | **0.771** | 0.875 |

Sensitivity is the share of resistant isolates the model called resistant;
specificity the share of susceptible ones it called susceptible. The two
columns matter separately, because the two errors do not cost the same: a
missed resistance means an antibiotic that will not work, a missed
susceptibility means a drug withheld without need.

**Gentamicin is the most predictable drug in the study** — 0.946 and 0.980,
with sensitivity and specificity within five points of each other in both
datasets. Its mechanism is the cleanest of the four: a small set of enzymes
that either act on the drug or do not, with no threshold and no partner gene.
Section 2.6 spends its length on exactly that distinction, and this row is
what it buys.

**Meropenem is the weakest, and the two datasets fail differently.** The NCBI
model is balanced; the EBI model reaches 0.919 accuracy while catching only
**72% of resistant isolates**. The reason is in the resistant column: only
21% of the EBI held-out set is resistant, so a model that leans towards
"susceptible" scores well on accuracy and badly where it counts. This is the
most consequential failure in the study: one resistant isolate in four is
called susceptible, and a carbapenem is what is reached for when the other
options have already failed.

**Trimethoprim-sulfamethoxazole fails the other way.** Both models
over-predict resistance — specificity 0.832 and 0.771 against sensitivity
0.927 and 0.979. The EBI model calls nearly a quarter of susceptible isolates
resistant, which is consistent with section 6: that dataset carries few `dfr`
calls, so its model cannot use the gene the mechanism turns on and leans on
whatever travels alongside it instead.

A single isolate shows the whole chain. `SAMEA104414848` is held out in the
EBI data and carries **no `dfr` and no `sul` gene at all**. The rule reads
that correctly and calls it susceptible; the laboratory agrees; the NCBI
model gives it a 3% chance of resistance. The EBI model gives it **92%**.
A drug whose mechanism requires two gene families, in an isolate that has
neither, called resistant by the model trained where those families were
rarely reported.

## 4. Results — RQ3: where the leakage lives

### 4.1 The threshold structure of quinolone resistance

One mechanism is worth establishing from the data, because the refined
ciprofloxacin rule depends on it.

![Figure 5](../results/figures/fig5_qrdr_threshold.png)

*Figure 5. Resistance rate against the number of QRDR mutations (NCBI).*

| QRDR mutations | PMQR | n | Resistant |
|---|---|---|---|
| 0 | none | 242 | 4% |
| 0 | present | 268 | 70% |
| 1 | none | 92 | 14% |
| 1 | present | 32 | 84% |
| 2 or more | none | 340 | 100% |
| 2 or more | present | 388 | 99% |

Resistance is a threshold at two mutations, not a gradient. One mutation leaves
86% of isolates susceptible; two leave none. A plasmid-mediated gene lifts an
isolate with no QRDR mutation from 4% to 70%.

### 4.2 SHAP analysis

![Figure 4](../results/figures/fig4_shap_importance.png)

*Figure 4. Mean |SHAP| for the NCBI ciprofloxacin model, causal genes marked.*

The four features with the highest mean |SHAP| are `parC_S80I` (1.69),
`gyrA_S83I` (1.39), `qnrS1` (0.71) and `qnrB1` (0.57). All four are causal.
Below them the ranking fills with genes that have no mechanism against
quinolones: `sul2` (0.38), `blaCTX-M-15` (0.35).

Those genes are not noise. They travel on the same plasmids and integrons as the
quinolone genes and mark the lineages that carry them. They predict, and what
they predict is ancestry.

### 4.3 Defining causality

A gene was classed as **causal** for a drug if it has a published mechanism
against that drug. The definition comes from the literature, not from the data,
and one function supplies both the rule and the feature set so the two cannot
drift apart.

### 4.4 The feature set experiment

Each model was trained three times: on the causal genes, on the remaining
genes, and on all 211.

![Figure 3](../results/figures/fig3_feature_sets.png)

*Figure 3. Leakage by feature set: one dot per antibiotic per dataset.*

| Feature set | NCBI mean leakage | EBI mean leakage | Mean grouped score |
|---|---|---|---|
| Causal only (9–25 genes) | **−0.003** | **−0.001** | 0.91 |
| Non-causal only (186–202 genes) | **−0.037** | **−0.063** | 0.83 |
| All genes (211) | −0.015 | −0.026 | 0.90 |

**Non-causal genes leak an order of magnitude more than causal ones:** −0.037
against −0.003 in the NCBI data, −0.063 against −0.001 in the EBI data. The
result holds in two independently collected and independently annotated
datasets, which is the strongest form the claim takes in this work. The ratio
itself is not quoted as a headline because it is a quotient of two small
numbers and moves a great deal on rounding; the absolute values are the claim.

Two readings of the middle row are worth separating. The non-causal genes still
score around 0.83 under grouped cross-validation, well above chance, so they do
carry real information: co-resistance is genuine, because the genes travel
together on the same mobile elements. But their score falls by 0.037 to 0.063
when relatives are separated, against 0.001 to 0.003 for the causal genes.

The practical consequence: **feature selection by biological knowledge both
raises the grouped score and nearly removes the leakage.** This also predicts
that approaches using raw genome or k-mer features, which cannot distinguish
causal from correlated signal, should leak considerably more.

---

## 5. Main finding: decomposing the apparent advantage

The stages between a naive baseline and the model's best case can be separated
and each measured.

![Figure 1](../results/figures/fig1_decomposition.png)

*Figure 1. Each stage's contribution, one dot per antibiotic per dataset.*

| Stage | Mean gain | Range | Positive on |
|---|---|---|---|
| Baseline design (naive rule → refined rule) | **+0.103** | −0.148 to +0.270 | 6 of 8 |
| Machine learning (refined rule → model) | **+0.020** | −0.026 to +0.170 | 3 of 8 |
| Lineage leakage (grouped CV → random CV) | +0.002 | −0.005 to +0.009 | 5 of 8 |

**Baseline design is the largest term, by an order of magnitude.**

The machine learning mean needs one correction before it is quoted. Of the eight
values, seven lie between −0.026 and +0.035; the eighth is +0.170, EBI
trimethoprim-sulfamethoxazole, where the rule fails because that source calls
few `dfr` genes. That is a broken baseline, not a modelling gain. **Excluding
it, the machine learning contribution averages −0.001.**

These gains are deliberately not expressed as percentages of a total. A
percentage decomposition only means something when every stage adds something,
and the machine learning stage subtracts on five of the eight.

The practical reading is that a study reporting 0.92 for a model, against no
baseline and with a random split, is reporting a number of which almost all is
reproducible by a lookup table over the known resistance genes.

---

## 6. Results — RQ5: the same species, called twice

Lineage leakage is a model learning its training population. This section asks
a question one dataset cannot: what happens when the genotype itself changes.

### 6.1 The gene calls differ

Both datasets were annotated with AMRFinderPlus. EBI used version 4.0.23 with
reference database 4.0 2025-07-16.1; the NCBI download is from November 2026,
roughly 17 months newer. EBI also publishes no detection-method field, so the
`COMPLETE`/`POINT` filter applied to the NCBI data could not be applied there.

![Figure 7](../results/figures/fig7_gene_calling.png)

*Figure 7. Prevalence of the most discrepant genes in each source.*

**28 of 107 genes present in at least 2% of either dataset differ five-fold or
more in prevalence.** The largest gaps:

| Gene | NCBI | EBI |
|---|---|---|
| `aac(6')-Ib-cr5` | 29% | 0.1% |
| `dfrA14` | 28% | 0.9% |
| `mrx(A)` | 27% | 0.0% |
| `aadA1` | 18% | 2.6% |
| `ompK35_E42RfsTer47` | 15% | 0.0% |
| `gyrA_D87N` | 12% | 0.2% |
| `kdeA` | 0.0% | 9% |

The carbapenemase alleles agree closely — `blaKPC-2` at 15.4% against 14.3%,
`blaOXA-48` at 7.5% against 8.0% — so this is not a wholesale incompatibility.
It is specific: particular point mutations and particular alleles are resolved
by one reference database and not the other.

### 6.2 A rule breaks

The consequence is visible in one antibiotic.

| | NCBI | EBI |
|---|---|---|
| TMP-SMX refined rule, balanced accuracy | **0.938** | **0.683** |
| Sensitivity | 92.1% | 37.7% |
| Isolates carrying any `dfr` gene | 69% | 34% |
| Isolates carrying any `sul` gene | 68% | 71% |

The two `sul` rows are nearly equal and the two `dfr` rows are not, which is
where the problem sits. The rule requires both genes, because the drug is a
combination and defeating one half leaves the other working. In the EBI data
**849 isolates carry `sul` without `dfr`, and 93% of them are resistant**; the
rule calls every one of them susceptible. In the NCBI data the same group is 89
isolates, and only 44% of those are resistant — there, carrying `sul` alone
really does predict a susceptible isolate.

The `dfr` genes are present in those bacteria — the laboratory results say so —
but that source's pipeline did not call them. The biology did not change; the
genotype did.

A likely contributing mechanism, **not verified here**, is that `dfr` genes sit
in class 1 integron cassettes, and short-read assemblies of repetitive integron
regions fragment easily. Confirming it would need the assemblies themselves.

### 6.3 How often it matters

Every held-out isolate from both datasets was scored by both datasets' models.

| | Isolates | Share |
|---|---|---|
| Scored | 1117 | |
| Two datasets reach opposite calls on at least one antibiotic | 449 | **40%** |
| Both models disagree with the rule on at least one | 327 | 29% |
| No disagreement anywhere | 487 | 44% |

| Antibiotic | Datasets disagree | Models against rule |
|---|---|---|
| Trimethoprim-sulfamethoxazole | **20%** | **21%** |
| Meropenem | 12% | 5% |
| Ciprofloxacin | 9% | 4% |
| Gentamicin | 4% | 3% |

**On two isolates in five, a reader with only one of these two datasets would
get an answer the other contradicts.** Part of that is genuine
population difference and part is the gene calling gap of section 6.1; the two
cannot be separated with these data, and section 9 treats the confound as a
limitation.

Gentamicin is the most stable antibiotic across every measurement in this study:
the lowest leakage (−0.001), the highest rule score (0.984 on EBI), and the
fewest disagreements (4%). Its mechanism is a small set of well-resolved enzymes, and
both pipelines call them alike.

---

## 7. Results — RQ4: faithfulness of the language model report

Twenty held-out isolates were passed through the language model layer
(`llama3.2:3b`, served locally by Ollama) and the generated reports checked
automatically against the structured input they were built from.

| Measure | Result |
|---|---|
| Reports generated | 20 / 20 |
| Genes invented (not in the prompt) | **0%** |
| Genes listed as absent, stated as present | **10%** |
| Resistance call contradicting the model | **20%** |
| Confidence level stated | 90% |
| Disclaimer present | 95% |
| Mean genes named per report | 4.1 |

**The model does not fabricate gene names.** Every gene named in all twenty
reports had been supplied in the prompt. The failures are of a different kind,
and the more serious one is the call reversal: in four of twenty reports the
text states the opposite of the prediction it was given. Two examples, quoted
from `results/rq4_faithfulness.csv`:

> "...predicted to be **susceptible to ciprofloxacin** due to the presence of
> two QRDR mutations: gyrA_S83I and parC_S80I."

The model was given `R`. The sentence contradicts itself as well as the data:
two QRDR mutations are the textbook indication of resistance, and the same
report goes on to quote the rule's call of `R` and describe the two as
agreeing.

> "Gentamicin is predicted to be resistant due to the presence of the
> aac(6')-Ib-cr5 gene, **which acts against gentamicin**."

This one is from the earlier sampling run. The model was given `S`, and the
biology is wrong in exactly the place the refined rule is careful: AAC(6')
enzymes act on amikacin, tobramycin and kanamycin, not on gentamicin.
Distinguishing them is the whole content of section 2.3. **The interpretation
layer does not know the biology the rule layer encodes**, and nothing in a
fluent paragraph signals which of the two is speaking.

### The measurement had to be fixed before it could be reported

Three faults were found in the check itself, two of them while preparing this
section.

**A negated phrase was read as its opposite.** `"not expected to be
effective"` contains the word `effective`, which the susceptible pattern
matched, so a report that correctly described a resistant prediction was
counted as contradicting it. Negated forms are now recognised and removed
before the susceptible patterns run.

**The noun form was missed.** `"the model predicts susceptibility"` states the
call as plainly as `"susceptible"` does, but the word boundary after
`susceptible` does not match it. One report in the sample was flagged for that
reason alone.

**The measurement was not reproducible.** Generation sampled at temperature
0.3, and two runs over the same twenty isolates with the same seed returned
30% and 40% for the same figure. A ten-point swing from sampling alone, on a
number this report quotes, in a study whose subject is reproducibility.
Temperature is now 0. Two isolates in the sample with identical gene profiles
produce byte-identical reports, which is the behaviour a fixed seed should
have had from the start.

**All four flags in the final run were then confirmed by reading the reports.**
The per-isolate table stores the full text of every report and the model's
calls beside it, so the rate above can be checked rather than taken on trust —
and auditing it by hand is what found the second fault.

### What this does and does not establish

This is a pilot: twenty isolates, one small local model, one prompt. The rates
are indicative, not precise; with n = 20 the resolution is five percentage
points, so a single report moves the figure. It is not a measurement of
language models in general, and a frontier model would likely behave
differently — that comparison is the obvious next experiment and costs very
little to run.

What it does establish is narrower and sufficient for the argument: **the
layer is not suitable for unsupervised use.** One report in five states the
wrong call, in confident prose, about a prediction the system itself got
right. This is the project's own thesis turned on its last component — the
most convincing-looking part of the system is the least reliable, and the only
reason its error rate is known at all is that it was measured. The interface
displays the check beside every report for that reason.

The check is heuristic and its limits should be stated. It matches gene names
and a small vocabulary of resistance, susceptibility and negation phrases
against the report text. It cannot see a paraphrase that names no gene, it
verifies stated facts rather than reasoning, and it treats the two directions
asymmetrically: the susceptible patterns match word families, the resistant
patterns do not. A report that says both things about one drug is counted as a
contradiction, which on this sample was the correct call every time it
happened.

---

## 8. Errors found during development

Examples of the methodological error this study criticises were found in its own
code. Each has a regression test.

**The carbapenemase list.** The meropenem rule initially used a fixed list of
eight alleles derived from the genes present in at least ten isolates. The
frequency filter is a modelling decision with no justification in a biological
lookup. Eighteen carbapenemase genes fell outside it, including `blaKPC-4`. The
rule was rewritten to match at family level and evaluated on full gene sets; its
score rose from 0.897 to 0.906, strengthening the RQ1 result.

**Reading the gene report.** Tested with a real MicroBIGG-E download, the
upload path read 53 genes from a 54-row file instead of 29: stress response and
virulence elements were being counted as resistance genes.

**The hallucination metric.** The first RQ4 measurement reported 45%
hallucination. Every flagged gene was a `present: 0` entry the report had
correctly described as absent — the metric was counting accurate reporting as
invention. It was split three ways and re-measured.

**The call-mismatch check.** The same check looked for sentences about a drug by
its canonical name, so a report writing "TMP-SMX will be effective" matched
nothing and scored as faithful. An alias table was added, along with an explicit
report of any antibiotic the text never discusses.

**The confidence reference set.** The similarity check compared an uploaded
isolate against every isolate in the dataset, including held-out ones, so a
held-out isolate matched itself and was reported as familiar.

**The naive meropenem rule** was a strawman and was replaced (section 2.6).

**The dilution claim.** Section 3.3 originally concluded that leakage is diluted
by singletons and that a denser dataset would show −0.140. The second dataset
contradicted it, and the explanation was corrected to lineage count.

**The negation blind spot.** The call-mismatch check read `"not expected to be
effective"` as a susceptible claim, because the phrase contains the word
`effective`. Reports that correctly described a resistant prediction were
counted as contradicting it, which inflated the rate this report quotes.

**The missing noun.** The same check matched `susceptible` but not
`susceptibility`, and flagged a report for a call it had stated correctly.
This one was found by reading the flagged reports rather than by a test — and
it could only be read because the per-isolate table had just started storing
them.

**Sampling in the measurement.** Report generation ran at temperature 0.3, so
two RQ4 runs over the same isolates with the same seed returned 30% and 40%
for the same figure. The seed controlled which isolates were sampled and
nothing about what was then generated from them.

**The RQ4 sample.** `measure_faithfulness` took a file path but always scored
with the default dataset's models and gene vocabulary, so passing it the EBI
download would have measured EBI isolates against NCBI models. It now takes a
dataset name and samples held-out isolates only.

---

## 9. Limitations

**Confounded datasets.** The two sources differ in both which isolates they hold
and how those isolates were assembled and annotated. The cross-source
disagreement of section 6.3 therefore cannot be attributed to population
difference or to pipeline difference alone. Separating them would need both
groups' pipelines run over the same genomes.

**No hyperparameter search.** XGBoost defaults were applied to every antibiotic
and dataset. A tuned model might close some of the gaps in section 3.1; the gaps
on EBI meropenem (−0.062) and NCBI TMP-SMX (−0.057) are large enough that tuning
is unlikely to reverse them, but this is not tested.

**Rule provenance.** The refined ciprofloxacin rule was designed after examining
the data, although the other three were written from the literature before being
scored.

**Model input.** Gene presence alone; copy number, expression and mutations
outside the catalogue are not represented. Porin disruption is split across 120
variants of which 108 fall below the frequency threshold, so 20% of isolates
carrying one are invisible to the model. The meropenem model weights `ble` five
times more heavily than `blaNDM-1` although the two co-occur in 235 of 236
isolates: `ble` is one feature covering all of them while `blaNDM` is split
across six alleles.

**Antibiotic selection in the NCBI data.** That download was filtered on the
availability of meropenem and ciprofloxacin results, so gentamicin and
trimethoprim-sulfamethoxazole are measured there on a selected subsample: an
isolate enters only if somebody also ran a carbapenem or a fluoroquinolone on
it. Which isolates those are is not random — carbapenem susceptibility is
tested when resistance is already suspected — so the gentamicin and TMP-SMX
subsets may be drawn from a more resistant population than a laboratory would
see. The direction and size of that effect are not measured here, and the
second dataset does not settle it: the EBI download was not filtered this
way, but it differs from the NCBI data in its annotation pipeline as well, so
a difference between the two scores cannot be read as the size of the
selection effect.

**Detection-method filter.** Applied to the NCBI data and not to the EBI data,
because the EBI export does not carry the field.

**Language model layer.** 20 isolates, one local model, a heuristic checker that
searches for gene names and a limited set of phrasings.

**Scope.** One species. Cross-species transfer was not tested, and the
cross-source result suggests it would be substantially harder.

**This is a research tool and must not be used for clinical decision support.**

---

## 10. Conclusion and future work

This study shows that the reported advantage of machine learning in genome-based
resistance prediction can be separated into components and that each component
can be measured.

On four antibiotics in two independent datasets, evaluated on held-out lineages,
a rule written from published resistance mechanisms beat a gradient-boosted
model on four of eight pairs, and lost three of the other four by less than
0.005. Baseline design was the largest term in the decomposition, averaging
+0.103; the machine learning term averaged +0.020, and −0.001 once the one pair
driven by a broken baseline is set aside.

Lineage leakage was shown to be a property of the feature set rather than of the
model: non-causal genes leak −0.037 and −0.063 against −0.003 and −0.001 for
causal genes, an order of magnitude, replicated in two independently annotated
datasets.

The second dataset also corrected a conclusion drawn from the first: what drives
leakage is the number of distinct lineages left in the training fold, not the
share of isolates that have relatives.

Finally, the two sources disagree. 28 of 107 common genes differ five-fold or
more in prevalence, a mechanism-based rule scoring 0.938 on one source scores
0.683 on the other, and two isolates in five receive opposite calls.
Genotype-based prediction depends on who called the genotype.

**Future work.** Assembly accession numbers are available for most isolates in
both datasets. Running one pipeline over both collections would separate the
population difference from the pipeline difference, which this study could not.
Pan-genome or k-mer features would test whether signal outside the catalogue is
a genuine contribution or further lineage recall; section 4.4 predicts the
latter. Aggregating allele-level features to the mechanism level — a single
"porin disruption" or "NDM family" feature — should both reduce leakage and
raise performance, and would also be robust to the allele-resolution differences
of section 6.1.

---

## References

1. NCBI Pathogen Detection Isolates Browser.
   https://www.ncbi.nlm.nih.gov/pathogens/isolates/
2. NCBI AMRFinderPlus.
   https://www.ncbi.nlm.nih.gov/pathogens/antimicrobial-resistance/AMRFinder
3. NCBI Pathogen Detection FAQ: SNP cluster accessions.
   https://www.ncbi.nlm.nih.gov/pathogens/faq/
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
10. EMBL-EBI Antimicrobial Resistance Portal (CABBAGE project).
    https://www.ebi.ac.uk/amr/
