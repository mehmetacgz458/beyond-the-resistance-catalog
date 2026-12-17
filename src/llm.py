"""Turn a prediction dict into a readable report, and measure its faithfulness."""

import json
import os
import re
import urllib.request

DISCLAIMER = ("Bu arac arastirma amaclidir ve klinik karar icin kullanilamaz.")

PROMPT_TEMPLATE = """You are writing a short technical report about one bacterial isolate.

STRICT RULES:
- Use ONLY the facts in the DATA block below. Never mention a gene, drug or
  mechanism that does not appear there.
- State the prediction for each antibiotic and the reason behind it.
- If the rule and the model disagree, say so explicitly.
- Mention the confidence level and explain what it means for the reader.
- Finish with exactly this sentence: "{disclaimer}"
- Write 3 to 5 short paragraphs in {language}.

DATA:
{data}
"""


def build_prompt(result: dict, language: str = "Turkish") -> str:
    """Build the LLM prompt from a prediction dict."""
    return PROMPT_TEMPLATE.format(
        disclaimer=DISCLAIMER,
        language=language,
        data=json.dumps(result, indent=2, ensure_ascii=False),
    )


def _post_json(url: str, payload: dict, headers: dict) -> dict:
    request = urllib.request.Request(
        url, data=json.dumps(payload).encode("utf-8"),
        headers={"Content-Type": "application/json", **headers},
    )
    with urllib.request.urlopen(request, timeout=120) as response:
        return json.loads(response.read().decode("utf-8"))


def _ollama(prompt: str, model: str = "llama3.1") -> str:
    data = _post_json(
        "http://localhost:11434/api/generate",
        {"model": model, "prompt": prompt, "stream": False},
        {},
    )
    return data["response"].strip()


def _anthropic(prompt: str, model: str = "claude-sonnet-4-5") -> str:
    key = os.environ.get("ANTHROPIC_API_KEY")
    if not key:
        raise RuntimeError("ANTHROPIC_API_KEY is not set")
    data = _post_json(
        "https://api.anthropic.com/v1/messages",
        {"model": model, "max_tokens": 1024,
         "messages": [{"role": "user", "content": prompt}]},
        {"x-api-key": key, "anthropic-version": "2023-06-01"},
    )
    return data["content"][0]["text"].strip()


def _template_report(result: dict) -> str:
    """Deterministic fallback used when no LLM backend is available."""
    lines = [f"Izolatta {result['n_genes']} direnc geni tespit edildi."]
    for drug, p in result["predictions"].items():
        call = "direncli" if p["model"]["call"] == "R" else "duyarli"
        lines.append(
            f"\n{drug.capitalize()}: model bu izolati {call} olarak tahmin ediyor "
            f"(olasilik {p['model']['probability']}). "
            f"Kural tabanli degerlendirme: {p['rule']['reason']}."
        )
        if not p["agreement"]:
            lines.append("Kural ile model ayni sonuca varmadi, dikkatle yorumlayin.")
    c = result["confidence"]
    lines.append(
        f"\nGuven seviyesi: {c['level']}. Egitim verisinde bu izolata benzeyen "
        f"{c['n_similar_in_training']} izolat var."
    )
    lines.append(f"\n{DISCLAIMER}")
    return "\n".join(lines)


def generate_report(result: dict, backend: str = "template",
                    model: str | None = None, language: str = "Turkish") -> str:
    """Produce the human-readable report. Falls back to the template on error."""
    if backend == "template":
        return _template_report(result)
    prompt = build_prompt(result, language)
    try:
        if backend == "ollama":
            return _ollama(prompt, model or "llama3.1")
        if backend == "anthropic":
            return _anthropic(prompt, model or "claude-sonnet-4-5")
        raise ValueError(f"Unknown backend: {backend}")
    except Exception as error:                      # noqa: BLE001
        return (f"[LLM unavailable: {error}]\n\n" + _template_report(result))


def _mentions(text: str, gene: str) -> bool:
    """True if the gene name appears as a whole token (blaOXA != blaOXA-48)."""
    pattern = r"(?<![\w\-])" + re.escape(gene) + r"(?![\w\-])"
    return re.search(pattern, text, flags=re.IGNORECASE) is not None


def check_faithfulness(report_text: str, result: dict,
                       vocabulary: list[str]) -> dict:
    """RQ4: does the report stay inside the facts it was given?"""
    present = set(result["genes_found"])
    mentioned = {g for g in vocabulary if _mentions(report_text, g)}
    unsupported = sorted(mentioned - present)

    call_errors = []
    for drug, p in result["predictions"].items():
        window = " ".join(s for s in re.split(r"(?<=[.!?])\s+", report_text)
                          if drug.lower() in s.lower())
        said_r = bool(re.search(r"diren[cç]|resistant", window, re.IGNORECASE))
        said_s = bool(re.search(r"duyarl|susceptible", window, re.IGNORECASE))
        expected_r = p["model"]["call"] == "R"
        if window and ((expected_r and said_s and not said_r) or
                       (not expected_r and said_r and not said_s)):
            call_errors.append(drug)

    return {
        "genes_mentioned": len(mentioned),
        "unsupported_genes": unsupported,
        "hallucination_rate": round(len(unsupported) / max(len(mentioned), 1), 3),
        "call_mismatches": call_errors,
        "disclaimer_present": DISCLAIMER[:30].lower() in report_text.lower(),
    }