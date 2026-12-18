"""Streamlit demo for the Beyond the Resistance Catalog project."""

import json
import sys
from pathlib import Path

import pandas as pd
import streamlit as st

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.data import load_raw_data, parse_pairs
from src.llm import generate_report, check_faithfulness
from src.models import load_training_data
from src.predict import (predict_isolate, genes_from_dataset,
                         genes_from_amrfinder_tsv)

RAW_PATH = ROOT / "data" / "raw" / "kpneumoniae_ast_2026-11-22.tsv"

st.set_page_config(page_title="Beyond the Resistance Catalog", layout="wide")


@st.cache_data
def get_raw():
    return load_raw_data(RAW_PATH)


@st.cache_data
def get_vocabulary():
    return list(load_training_data()["genes"])


@st.cache_data(show_spinner=False)
def cached_report(result_json: str, backend: str, model: str | None) -> str:
    """Cache by content so switching isolates does not re-run the LLM."""
    return generate_report(json.loads(result_json), backend=backend, model=model)


st.title("Beyond the Resistance Catalog")
st.caption("Soy sızıntısına dayanıklı antibiyotik direnci tahmini "
           "ve LLM destekli yorumlama")

with st.sidebar:
    st.header("Girdi")
    mode = st.radio("Kaynak", ["Veri setinden izolat", "AMRFinderPlus .tsv yükle"])

    gene_set, true_ast, label = None, None, ""

    if mode == "Veri setinden izolat":
        df = get_raw()
        options = df["BioSample"].tolist()
        biosample = st.selectbox("BioSample", options, index=0)
        gene_set = genes_from_dataset(df, biosample)
        row = df.loc[df["BioSample"] == biosample].iloc[0]
        true_ast = parse_pairs(row["AST phenotypes"])
        label = biosample
    else:
        uploaded = st.file_uploader("AMRFinderPlus çıktısı (.tsv)", type=["tsv", "txt"])
        if uploaded is not None:
            gene_set = genes_from_amrfinder_tsv(uploaded)
            label = uploaded.name

    st.header("LLM")
    backend = st.selectbox("Arka uç", ["template", "ollama", "anthropic"])
    model_name = None
    if backend == "ollama":
        model_name = st.text_input("Model", value="llama3.2:3b")
    st.caption("template = LLM'siz şablon, her zaman çalışır")

if not gene_set:
    st.info("Soldan bir izolat seçin veya bir AMRFinderPlus dosyası yükleyin.")
    st.stop()

result = predict_isolate(gene_set)
conf = result["confidence"]

col1, col2, col3 = st.columns(3)
col1.metric("Tespit edilen gen", result["n_genes"])
col2.metric("Güven", conf["level"])
col3.metric("Benzer izolat (eğitimde)", conf["n_similar_in_training"])

if conf["level"] == "low":
    st.warning("Eğitim verisinde bu izolata benzeyen örnek az. "
               "Model görmediği bir soyla karşılaşmış olabilir, tahmine temkinli yaklaşın.")
if mode == "Veri setinden izolat":
    st.caption("Not: seçilen izolat eğitim verisinin içindedir, "
               "bu yüzden tahmin iyimser okunmalıdır.")

st.divider()

columns = st.columns(len(result["predictions"]))
for column, (drug, pred) in zip(columns, result["predictions"].items()):
    with column:
        st.subheader(drug.capitalize())

        call = "DİRENÇLİ" if pred["model"]["call"] == "R" else "DUYARLI"
        st.markdown(f"### {call}")
        st.progress(pred["model"]["probability"],
                    text=f"Direnç olasılığı {pred['model']['probability']:.0%}")

        st.markdown(f"**Kural:** {pred['rule']['call']} — {pred['rule']['reason']}")

        if pred["agreement"]:
            st.success("Kural ve model aynı sonuçta")
        else:
            st.error("Kural ve model ayrışıyor — dikkatle yorumlayın")

        if true_ast and drug in true_ast:
            st.info(f"Laboratuvar sonucu (AST): **{true_ast[drug]}**")

        st.markdown("**Karara en çok etki eden genler**")
        st.dataframe(
            pd.DataFrame(pred["top_features"]).assign(
                durum=lambda d: d["present"].map({1: "var", 0: "yok"})
            )[["gene", "durum", "shap"]],
            hide_index=True, use_container_width=True,
        )

st.divider()
st.subheader("Rapor")

with st.spinner("Rapor oluşturuluyor..."):
    report = cached_report(json.dumps(result, sort_keys=True), backend, model_name)
st.write(report)

with st.expander("Rapor sadakat kontrolü (RQ4)"):
    check = check_faithfulness(report, result, vocabulary=get_vocabulary())
    st.json(check)
    if check["unsupported_genes"]:
        st.error(f"Raporda izolatta bulunmayan gen(ler) geçiyor: "
                 f"{', '.join(check['unsupported_genes'])}")
    elif check["call_mismatches"]:
        st.error(f"Rapor şu antibiyotiklerde modelle çelişiyor: "
                 f"{', '.join(check['call_mismatches'])}")
    else:
        st.success("Rapor verilen bilgilerin dışına çıkmadı.")

with st.expander("Ham tahmin çıktısı (JSON)"):
    st.json(result)