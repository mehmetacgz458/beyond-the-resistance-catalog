"""Streamlit interface for the Beyond the Resistance Catalog project."""

import io
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import streamlit as st

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.data import load_raw_data, parse_pairs
from src.datasets import DATASETS, DEFAULT_DATASET, raw_path
from src.figures import dataset_comparison, shap_bar
from src.llm import check_faithfulness, generate_report
from src.models import available_datasets, load_model, load_training_data
from src.predict import (genes_from_amrfinder_tsv, genes_from_dataset,
                         predict_isolate)
from src.report_pdf import build_pdf
from src.rules import DISPLAY_NAMES, causal_genes_for

st.set_page_config(page_title="Beyond the Resistance Catalog", layout="wide")


@st.cache_data(show_spinner=False)
def get_raw(dataset: str) -> pd.DataFrame:
    return load_raw_data(raw_path(dataset))


@st.cache_data(show_spinner=False)
def get_bundle(dataset: str) -> dict:
    """Held-out isolate list, gene vocabulary and per-model metadata."""
    stored = load_training_data(dataset)
    return {
        "test_isolates": stored["test_isolates"],
        "genes": list(stored["genes"]),
        "n_train": len(stored["train_isolates"]),
        "split": stored["split"],
        "models": {drug: {k: v for k, v in load_model(drug, dataset).items()
                          if k != "model"}
                   for drug in DISPLAY_NAMES},
    }


@st.cache_data(show_spinner=False)
def held_out_menu(dataset: str) -> tuple[list[str], dict[str, int]]:
    """Held-out isolates, the ones with laboratory results first.

    An isolate whose AST phenotypes are all "not determined" has nothing to
    check a prediction against, so it makes a poor demonstration. They stay in
    the list - they are legitimate held-out isolates - but they sort last and
    say so.
    """
    raw = get_raw(dataset)
    tested = set(get_bundle(dataset)["test_isolates"])
    counts = {}
    for biosample, cell in zip(raw["BioSample"], raw["AST phenotypes"]):
        if biosample in tested:
            calls = parse_pairs(cell)
            counts[biosample] = sum(1 for drug in DISPLAY_NAMES
                                    if calls.get(drug) in ("R", "S"))
    order = sorted(counts, key=lambda b: (-counts[b], b))
    return order, counts


@st.cache_data(show_spinner=False)
def cached_report(result_json: str, backend: str, model: str | None) -> str:
    """Cache by content so switching isolates does not re-run the LLM."""
    return generate_report(json.loads(result_json), backend=backend, model=model)


def call_label(letter: str) -> str:
    return "Resistant" if letter == "R" else "Susceptible"


# --------------------------------------------------------------------------
# Sidebar
# --------------------------------------------------------------------------

trained = available_datasets()
if not trained:
    st.error("No trained models found. Run `python -c \"from src.models import "
             "train_all; train_all()\"` first.")
    st.stop()

with st.sidebar:
    st.header("Model")
    dataset = st.selectbox(
        # Not "training dataset": the choice also decides which isolates the
        # list below offers, and those are the held-out ones.
        "Dataset",
        trained,
        index=trained.index(DEFAULT_DATASET) if DEFAULT_DATASET in trained else 0,
        format_func=lambda name: DATASETS[name]["label"],
    )
    st.caption(DATASETS[dataset]["note"])

    bundle = get_bundle(dataset)
    st.caption(f"{bundle['n_train']} training isolates · "
               f"{len(bundle['test_isolates'])} held out · "
               f"split on {bundle['split']['grouped_on']}")

    st.divider()
    st.header("Isolate")
    source = st.radio("Source",
                      ["Held-out isolate", "Upload AMRFinderPlus .tsv"],
                      label_visibility="collapsed")

    gene_set, lab_result, title = None, None, ""

    if source == "Held-out isolate":
        raw = get_raw(dataset)
        options, ast_counts = held_out_menu(dataset)
        biosample = st.selectbox(
            "BioSample", options,
            format_func=lambda b: (f"{b}  ·  {ast_counts[b]} lab result"
                                   f"{'' if ast_counts[b] == 1 else 's'}"))
        gene_set = genes_from_dataset(raw, biosample)
        row = raw.loc[raw["BioSample"] == biosample].iloc[0]
        lab_result = parse_pairs(row["AST phenotypes"])
        title = biosample
        st.caption("Held-out isolates only. No model on this page was fitted "
                   "to any of them, and neither were their close relatives. "
                   "Isolates with the most laboratory results are listed "
                   "first, since those are the ones a prediction can be "
                   "checked against.")
    else:
        uploaded = st.file_uploader("AMRFinderPlus report", type=["tsv", "txt"])
        if uploaded is not None:
            gene_set = genes_from_amrfinder_tsv(uploaded)
            title = uploaded.name

    st.divider()
    st.header("Report")
    backend = st.selectbox("Language model", ["template", "ollama", "anthropic"])
    model_name = None
    if backend == "ollama":
        model_name = st.text_input("Model name", value="llama3.2:3b")
    st.caption("`template` writes the report without a language model and "
               "always works.")


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------

st.title("Beyond the Resistance Catalog")
st.caption("Antibiotic resistance prediction measured against the known "
           "resistance genes, with lineage leakage controlled")

# `is None` rather than a falsy check: an isolate that carries no resistance
# gene at all yields an empty set, which is a real and interesting input - the
# susceptible end of the range - and an emptiness test refused it as if
# nothing had been selected.
if gene_set is None:
    st.info("Pick a held-out isolate or upload an AMRFinderPlus report to start.")
    st.stop()

if not gene_set:
    st.warning("No resistance gene was called in this report. The rules will "
               "read every antibiotic as susceptible; the models still score "
               "it.")

# Every dataset scores the isolate, not just the selected one: the point of
# having two is seeing where they part company.
per_dataset = {name: predict_isolate(gene_set, dataset=name) for name in trained}
result = per_dataset[dataset]
confidence = result["confidence"]

head = st.columns([2, 1, 1, 1])
head[0].metric("Isolate", title)
head[1].metric("Resistance genes found", result["n_genes"])
head[2].metric("Confidence", confidence["level"].capitalize())
head[3].metric("Similar isolates in training",
               confidence["n_similar_in_training"])

st.caption(
    f"Similarity is Jaccard overlap of gene sets: {confidence['n_similar_in_training']} "
    f"of the {bundle['n_train']} training isolates share at least "
    f"{confidence['threshold']:.0%} of this isolate's genes. Confidence reads "
    f"high at 10 or more, medium at 3, low below that.")

if confidence["level"] == "low":
    st.warning(
        "Few training isolates resemble this one, so the model is "
        "extrapolating. The rule does not depend on training data and is the "
        "steadier read here.")

# --- Which genes, and what they act on ------------------------------------
#
# The gene set is the only input to everything else on the page, and it was
# reachable only through the raw JSON panel at the very bottom. A reader
# cannot judge a prediction without seeing what it was made from.

st.markdown("**Genes found, by the antibiotic they act on**")

accounted = set()
for drug in result["predictions"]:
    causal = sorted(causal_genes_for(drug, sorted(gene_set)))
    accounted.update(causal)
    shown = " ".join(f"`{g}`" for g in causal) if causal else "_none_"
    st.markdown(f"{DISPLAY_NAMES[drug]} &nbsp;&nbsp; {shown}")

rest = sorted(set(gene_set) - accounted)
if rest:
    st.markdown(
        f"No known mechanism against these four &nbsp;&nbsp; "
        + " ".join(f"`{g}`" for g in rest))
    st.caption(
        "The last row is not noise: these genes are in the model's feature "
        "space and can move a prediction, which is what RQ3 measures. The "
        "rules ignore them.")

st.divider()

# --- Summary table ---------------------------------------------------------

st.subheader("Summary")

rows = []
for drug, pred in result["predictions"].items():
    rows.append({
        "Antibiotic": DISPLAY_NAMES[drug],
        "Laboratory (AST)": call_label(lab_result[drug])
                            if lab_result and drug in lab_result else "—",
        "Rule": call_label(pred["rule"]["call"]),
        "Why the rule says so": pred["rule"]["reason"],
        "Model": call_label(pred["model"]["call"]),
        # Stored as 0-100, not 0-1. ProgressColumn applies `format` to the
        # raw value, so a probability of 0.95 with format "%.0f%%" printed
        # "1%" beside a bar that was almost full.
        "Resistance probability": round(pred["model"]["probability"] * 100),
        "Rule and model agree": "yes" if pred["agreement"] else "no",
    })

st.dataframe(
    pd.DataFrame(rows), hide_index=True, use_container_width=True,
    column_config={
        "Resistance probability": st.column_config.ProgressColumn(
            "Resistance probability", min_value=0, max_value=100,
            format="%d%%"),
    },
)

disagreements = [r["Antibiotic"] for r in rows
                 if r["Rule and model agree"] == "no"]
if disagreements:
    st.info(f"Rule and model disagree on: {', '.join(disagreements)}. "
            "The detail tabs below show which genes moved the model.")

# --- the same isolate through every dataset -------------------------------

if len(trained) > 1:
    st.divider()
    st.subheader("Both datasets on this isolate")
    st.caption(
        "Each model was trained on a different collection of isolates. The "
        "rule is the same in every row: it reads the genes and knows nothing "
        "about training data. Where the two models part company and the rule "
        "does not, the disagreement comes from what each model was trained on.")

    figure, axis = plt.subplots(figsize=(7.6, 0.52 * len(result["predictions"]) + 1.5))
    dataset_comparison(per_dataset,
                       labels={n: DATASETS[n]["label"] for n in trained}, ax=axis)
    st.pyplot(figure, use_container_width=True)
    plt.close(figure)

    # Two different questions, reported separately. "The datasets agree" says
    # nothing about whether either of them agrees with the rule, and a single
    # cheerful message covering both would hide the comparison this project
    # exists to make.
    split, against_rule = [], []
    for drug in result["predictions"]:
        calls = {n: per_dataset[n]["predictions"][drug]["model"]["call"]
                 for n in trained}
        rule = result["predictions"][drug]["rule"]["call"]
        if len(set(calls.values())) > 1:
            split.append(f"**{DISPLAY_NAMES[drug]}** (" +
                         ", ".join(f"{DATASETS[n]['label'].split()[0]} "
                                   f"{call_label(c).lower()}"
                                   for n, c in calls.items()) + ")")
        elif next(iter(calls.values())) != rule:
            against_rule.append(
                f"**{DISPLAY_NAMES[drug]}** (models {call_label(next(iter(calls.values()))).lower()}, "
                f"rule {call_label(rule).lower()})")

    if split:
        st.warning("**The two datasets reach opposite calls on:** "
                   + "; ".join(split)
                   + ". Treat these as unresolved rather than taking the "
                     "selected dataset's answer.")
    else:
        st.success("Both datasets reach the same call on every antibiotic. "
                   "That is agreement between the two models, not between the "
                   "models and the rule.")

    if against_rule:
        st.info("**Both models disagree with the rule on:** "
                + "; ".join(against_rule)
                + ". The rule reads the gene list directly, so a disagreement "
                  "means the models are using something the known resistance "
                  "genes do not account for - or that a gene the rule needs "
                  "was not called. The tabs below show which genes moved each "
                  "prediction.")

st.divider()

# --- Per-antibiotic detail -------------------------------------------------

st.subheader("What drove each prediction")

tabs = st.tabs([DISPLAY_NAMES[d] for d in result["predictions"]])
for tab, (drug, pred) in zip(tabs, result["predictions"].items()):
    with tab:
        left, right = st.columns([3, 2])

        with left:
            if pred["top_features"]:
                figure, axis = plt.subplots(
                    figsize=(6.4, max(1.8, 0.45 * len(pred["top_features"]) + 1)))
                shap_bar(pred["top_features"], drug,
                         pred["model"]["probability"], ax=axis)
                st.pyplot(figure, use_container_width=True)
                plt.close(figure)
            else:
                st.caption("No gene moved this prediction measurably.")

        with right:
            st.markdown(f"**Rule — {call_label(pred['rule']['call'])}**")
            st.markdown(pred["rule"]["reason"])
            st.markdown(f"**Model — {call_label(pred['model']['call'])}** "
                        f"({pred['model']['probability']:.0%} resistant)")
            if lab_result and drug in lab_result:
                st.markdown(f"**Laboratory — {call_label(lab_result[drug])}**")
            meta = bundle["models"][drug]
            st.caption(f"Trained on {meta['n_train']} isolates from "
                       f"{DATASETS[dataset]['label']}, "
                       f"{len(meta['features'])} gene features. "
                       f"{meta['resistant_rate']:.0%} of them were resistant.")

st.divider()

# --- Narrative report ------------------------------------------------------

st.subheader("Written report")

with st.spinner("Writing the report…"):
    report = cached_report(json.dumps(result, sort_keys=True), backend, model_name)
st.write(report)

# Computed outside the expander: the PDF below needs it whether or not the
# reader opens the panel.
check = check_faithfulness(report, result, vocabulary=bundle["genes"])

with st.expander("Faithfulness check (RQ4)"):
    st.caption("Checks the written report against the numbers it was given: "
               "genes it names that the isolate does not carry, calls that "
               "contradict the model, and antibiotics it failed to discuss.")
    if check["unsupported_genes"]:
        st.error("Names genes the isolate does not carry: "
                 + ", ".join(check["unsupported_genes"]))
    elif check["call_mismatches"]:
        st.error("Contradicts the model on: " + ", ".join(check["call_mismatches"]))
    elif check["drugs_not_discussed"]:
        st.warning("Does not discuss: " + ", ".join(
            DISPLAY_NAMES[d] for d in check["drugs_not_discussed"]))
    else:
        st.success("The report stayed within what it was given.")
    st.json(check)

st.divider()

# --- Download --------------------------------------------------------------

st.subheader("Take it away")
st.caption("A PDF with the summary, the SHAP charts, the same isolate scored "
           "by every dataset's model, and a note on how the numbers were made.")

pdf_buffer = io.BytesIO()
build_pdf(result, pdf_buffer, title=title, lab_result=lab_result,
          report_text=report, faithfulness=check, gene_set=gene_set)

st.download_button(
    "Download the report (PDF)",
    data=pdf_buffer.getvalue(),
    file_name=f"resistance-report-{title.replace('.tsv', '')}-{dataset}.pdf",
    mime="application/pdf",
    type="primary",
)

with st.expander("Raw prediction output (JSON)"):
    st.json(result)
