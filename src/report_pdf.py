"""Build a PDF report for one isolate.

The report is meant to be read away from the interface, so it carries the
things the screen shows plus the two it cannot: the same isolate scored by
every dataset's model, and a short note on how the numbers were produced. A
prediction handed over without its provenance invites more confidence than it
has earned.
"""

import io
from datetime import date

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.platypus import (Image, KeepTogether, Paragraph,
                                SimpleDocTemplate, Spacer, Table, TableStyle)

from .datasets import DATASETS
from .figures import BLUE, INK, INK_SOFT, ORANGE
from .models import available_datasets, load_model, load_training_data
from .predict import predict_isolate
from .rules import DISPLAY_NAMES

GRID_RULE = colors.HexColor("#e4e4e4")
INK_C = colors.HexColor(INK)
SOFT_C = colors.HexColor(INK_SOFT)
ORANGE_C = colors.HexColor(ORANGE)
BLUE_C = colors.HexColor(BLUE)


def _styles() -> dict:
    base = getSampleStyleSheet()
    return {
        "title": ParagraphStyle("title", parent=base["Title"], fontSize=18,
                                leading=22, alignment=TA_LEFT,
                                textColor=INK_C, spaceAfter=2),
        "sub": ParagraphStyle("sub", parent=base["Normal"], fontSize=9.5,
                              leading=13, textColor=SOFT_C, spaceAfter=14),
        "h2": ParagraphStyle("h2", parent=base["Heading2"], fontSize=12,
                             leading=15, textColor=INK_C,
                             spaceBefore=16, spaceAfter=7),
        "body": ParagraphStyle("body", parent=base["Normal"], fontSize=9.5,
                               leading=14, textColor=INK_C, spaceAfter=7),
        "note": ParagraphStyle("note", parent=base["Normal"], fontSize=8.5,
                               leading=12, textColor=SOFT_C, spaceAfter=5),
    }


def _table(rows, widths, highlight_column=None):
    table = Table(rows, colWidths=widths, hAlign="LEFT", repeatRows=1)
    style = [
        ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
        ("FONTSIZE", (0, 0), (-1, -1), 8.5),
        ("TEXTCOLOR", (0, 0), (-1, -1), INK_C),
        ("LINEBELOW", (0, 0), (-1, 0), 0.8, GRID_RULE),
        ("LINEBELOW", (0, 1), (-1, -2), 0.4, GRID_RULE),
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("TOPPADDING", (0, 0), (-1, -1), 5),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
        ("LEFTPADDING", (0, 0), (0, -1), 0),
    ]
    if highlight_column is not None:
        for row_index, row in enumerate(rows[1:], start=1):
            value = str(row[highlight_column])
            if value.startswith("Resistant"):
                style.append(("TEXTCOLOR", (highlight_column, row_index),
                              (highlight_column, row_index), ORANGE_C))
            elif value.startswith("Susceptible"):
                style.append(("TEXTCOLOR", (highlight_column, row_index),
                              (highlight_column, row_index), BLUE_C))
    table.setStyle(TableStyle(style))
    return table


def _call(letter: str) -> str:
    return "Resistant" if letter == "R" else "Susceptible"


def _comparison_image(per_dataset, width=165 * mm):
    """The dataset comparison chart, sized for the page."""
    from .figures import dataset_comparison

    drugs = len(next(iter(per_dataset.values()))["predictions"])
    height = 0.52 * drugs + 1.5
    figure, axis = plt.subplots(figsize=(7.6, height))
    dataset_comparison(per_dataset,
                       labels={n: DATASETS[n]["label"] for n in per_dataset},
                       ax=axis)
    buffer = io.BytesIO()
    figure.savefig(buffer, format="png", dpi=190, bbox_inches="tight")
    plt.close(figure)
    buffer.seek(0)
    return Image(buffer, width=width, height=width * height / 7.6)


def _chart_image(top_features, drug, probability, width=165 * mm):
    """Render one SHAP chart into memory, sized for the page."""
    from .figures import shap_bar

    height = max(1.7, 0.42 * len(top_features) + 1.0)
    figure, axis = plt.subplots(figsize=(7.4, height))
    shap_bar(top_features, drug, probability, ax=axis)
    buffer = io.BytesIO()
    figure.savefig(buffer, format="png", dpi=190, bbox_inches="tight")
    plt.close(figure)
    buffer.seek(0)
    return Image(buffer, width=width, height=width * height / 7.4)


def cross_dataset_table(gene_set, datasets=None) -> list[list[str]]:
    """Score one isolate with every dataset's model.

    The point of the project in one table. The rule is the same in every row
    because it was written from the mechanism; the models differ because each
    learned the resistance genes that happened to circulate in its own
    collection.
    """
    datasets = datasets or available_datasets()
    header = ["Antibiotic", "Rule"] + [DATASETS[d]["label"].split("—")[-1].strip()
                                       for d in datasets]
    rows = [header]
    per_dataset = {d: predict_isolate(gene_set, dataset=d) for d in datasets}
    for drug in DISPLAY_NAMES:
        first = per_dataset[datasets[0]]["predictions"].get(drug)
        if first is None:
            continue
        row = [DISPLAY_NAMES[drug], _call(first["rule"]["call"])]
        for d in datasets:
            prediction = per_dataset[d]["predictions"][drug]
            row.append(f'{_call(prediction["model"]["call"])} '
                       f'({prediction["model"]["probability"]:.0%})')
        rows.append(row)
    return rows


def build_pdf(result: dict, buffer, title: str,
              lab_result: dict | None = None,
              report_text: str = "",
              faithfulness: dict | None = None,
              gene_set=None) -> None:
    """Write the report for one isolate into `buffer`."""
    style = _styles()
    document = SimpleDocTemplate(
        buffer, pagesize=A4,
        leftMargin=22 * mm, rightMargin=22 * mm,
        topMargin=20 * mm, bottomMargin=18 * mm,
        title=f"Resistance report - {title}", author="Beyond the Resistance Catalog")

    dataset = result.get("dataset", "global")
    stored = load_training_data(dataset)
    split = stored["split"]
    confidence = result["confidence"]
    flow = []

    flow.append(Paragraph("Antibiotic resistance report", style["title"]))
    flow.append(Paragraph(
        f"{title} &nbsp;·&nbsp; {DATASETS[dataset]['label']} &nbsp;·&nbsp; "
        f"{date.today().isoformat()}", style["sub"]))

    # --- what was found ---
    flow.append(Paragraph("Input", style["h2"]))
    flow.append(Paragraph(
        f"{result['n_genes']} resistance genes were called with a confident "
        f"detection method. Confidence in the prediction is "
        f"<b>{confidence['level']}</b>: {confidence['n_similar_in_training']} "
        f"training isolates resemble this one at a Jaccard similarity of "
        f"{confidence['threshold']:.2f} or above, the closest at "
        f"{confidence['max_similarity']:.2f}.", style["body"]))
    if confidence["level"] == "low":
        flow.append(Paragraph(
            "Few training isolates resemble this one, so the model is "
            "extrapolating. The rule does not depend on training data and is "
            "the steadier read here.", style["note"]))
    flow.append(Paragraph("Genes found: " + (", ".join(result["genes_found"])
                                             or "none"), style["note"]))

    # --- summary ---
    flow.append(Paragraph("Prediction", style["h2"]))
    rows = [["Antibiotic", "Laboratory", "Rule", "Model", "Resistance probability"]]
    for drug, prediction in result["predictions"].items():
        rows.append([
            DISPLAY_NAMES[drug],
            _call(lab_result[drug]) if lab_result and lab_result.get(drug) in ("R", "S") else "not tested",
            _call(prediction["rule"]["call"]),
            _call(prediction["model"]["call"]),
            f'{prediction["model"]["probability"]:.0%}',
        ])
    flow.append(_table(rows, [46 * mm, 26 * mm, 28 * mm, 28 * mm, 38 * mm],
                       highlight_column=3))

    disagreements = [DISPLAY_NAMES[d] for d, p in result["predictions"].items()
                     if not p["agreement"]]
    if disagreements:
        flow.append(Spacer(1, 6))
        flow.append(Paragraph(
            "Rule and model disagree on " + ", ".join(disagreements) +
            ". The charts below show which genes moved the model.", style["note"]))

    # --- the same isolate across datasets ---
    if gene_set is not None and len(available_datasets()) > 1:
        flow.append(Paragraph("The same isolate, scored by each dataset's model",
                              style["h2"]))
        flow.append(Paragraph(
            "Each model was trained on a different collection of isolates. The "
            "rule is identical in every row because it was written from the "
            "resistance mechanism rather than fitted to a sample; where the "
            "models disagree with each other, the disagreement is a property "
            "of the data each was trained on, not of this isolate.",
            style["body"]))
        flow.append(_comparison_image(
            {name: predict_isolate(gene_set, dataset=name)
             for name in available_datasets()}))
        flow.append(Spacer(1, 6))
        comparison = cross_dataset_table(gene_set)
        widths = [44 * mm] + [(122 / (len(comparison[0]) - 1)) * mm] * (len(comparison[0]) - 1)
        flow.append(_table(comparison, widths))

    # --- written report ---
    if report_text:
        flow.append(Paragraph("Interpretation", style["h2"]))
        for paragraph in [p.strip() for p in report_text.split("\n") if p.strip()]:
            flow.append(Paragraph(paragraph.replace("&", "&amp;"), style["body"]))
        if faithfulness:
            problems = []
            if faithfulness.get("unsupported_genes"):
                problems.append("names genes the isolate does not carry ("
                                + ", ".join(faithfulness["unsupported_genes"]) + ")")
            if faithfulness.get("call_mismatches"):
                problems.append("contradicts the model on "
                                + ", ".join(faithfulness["call_mismatches"]))
            if faithfulness.get("drugs_not_discussed"):
                problems.append("does not discuss "
                                + ", ".join(faithfulness["drugs_not_discussed"]))
            flow.append(Paragraph(
                "Automated check of the text above: " +
                ("; ".join(problems) if problems
                 else "stayed within the facts it was given."), style["note"]))

    # --- per-antibiotic charts ---
    flow.append(Paragraph("What drove each prediction", style["h2"]))
    flow.append(Paragraph(
        "Each bar is one gene's contribution to this isolate's score. Orange "
        "pushes the prediction towards resistant, blue towards susceptible. "
        "A gene marked absent contributed by not being there.", style["body"]))

    for drug, prediction in result["predictions"].items():
        caption = Paragraph(
            f"<b>{DISPLAY_NAMES[drug]}</b> &nbsp;·&nbsp; rule: "
            f"{prediction['rule']['reason']}", style["note"])
        body = (_chart_image(prediction["top_features"], drug,
                             prediction["model"]["probability"])
                if prediction["top_features"]
                else Paragraph("No gene moved this prediction measurably.",
                               style["note"]))
        # The caption names the drug the chart is about, so a page break
        # between them would leave a chart no reader can identify.
        flow.append(KeepTogether([caption, body, Spacer(1, 8)]))

    # --- method ---
    flow.append(Paragraph("How these numbers were produced", style["h2"]))
    bundle = load_model(next(iter(result["predictions"])), dataset)
    flow.append(Paragraph(
        f"Gradient-boosted trees (XGBoost) over binary gene presence, one "
        f"model per antibiotic, trained on {bundle['n_train']} isolates from "
        f"{DATASETS[dataset]['label']} using {len(bundle['features'])} gene "
        f"features. Attributions are exact Shapley values from the tree "
        f"structure.", style["body"]))
    flow.append(Paragraph(
        f"Training and held-out isolates were split on {split['grouped_on']} "
        f"at {split['test_size']:.0%}, so no lineage appears on both sides. "
        f"Bacteria reproduce clonally, and a random split would place "
        f"near-identical isolates in both halves, letting a model score well "
        f"by recognising the lineage rather than the resistance.", style["body"]))
    flow.append(Paragraph(
        "The rule is a published-mechanism lookup, not a fitted model: it "
        "reads the gene list and applies the known resistance mechanism for "
        "each drug. It is the baseline the model has to beat to be worth "
        "using.", style["body"]))
    flow.append(Paragraph(
        "Research tool. Genotype prediction does not replace a laboratory "
        "susceptibility test and must not be used to choose treatment.",
        style["note"]))

    document.build(flow)
