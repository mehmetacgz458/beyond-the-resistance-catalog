"""Turn a prediction dict into a readable report, and measure its faithfulness."""

import json
import os
import re
import urllib.request

DISCLAIMER = ("This is a research tool and must not be used for clinical decisions.")

PROMPT_TEMPLATE = """You are writing a short technical report about one bacterial isolate.

HOW TO READ THE DATA:
- call "R" means RESISTANT: the antibiotic will NOT work against this isolate.
- call "S" means SUSCEPTIBLE: the antibiotic is expected to work.
- confidence.level is a word ("high", "medium" or "low"). Never report a number
  as the confidence level.
- n_similar_in_training counts ISOLATES, not genes.

STRICT RULES:
- Use ONLY the facts in the DATA block below. Never mention a gene, drug or
  mechanism that does not appear there.
- Never invent numbers. Only quote values that appear in the DATA block.
- State the prediction for each antibiotic and the reason behind it.
- If the rule and the model disagree, say so explicitly.
- Mention the confidence level and explain what it means for the reader.
- Finish with exactly this sentence: "{disclaimer}"
- Write 2 to 3 short paragraphs in {language}. Be brief; do not repeat yourself.

DATA:
{data}
"""


def build_prompt(result: dict, language: str = "English") -> str:
    """Build the LLM prompt from a prediction dict.

    The internal similarity threshold is removed first: it is a constant of
    the method, not a fact about the isolate, and small models tend to quote
    it as if it were a confidence score.
    """
    trimmed = json.loads(json.dumps(result))
    trimmed.get("confidence", {}).pop("threshold", None)
    return PROMPT_TEMPLATE.format(
        disclaimer=DISCLAIMER,
        language=language,
        data=json.dumps(trimmed, indent=2, ensure_ascii=False),
    )


def _post_json(url: str, payload: dict, headers: dict) -> dict:
    request = urllib.request.Request(
        url, data=json.dumps(payload).encode("utf-8"),
        headers={"Content-Type": "application/json", **headers},
    )
    with urllib.request.urlopen(request, timeout=120) as response:
        return json.loads(response.read().decode("utf-8"))


def _ollama(prompt: str, model: str = "llama3.2:3b",
            temperature: float = 0.0) -> str:
    """Call a locally running Ollama model.

    num_predict caps the answer length, which is what keeps generation on a
    CPU inside the request timeout.

    Temperature defaults to 0. It was 0.3, and two RQ4 runs over the same
    twenty isolates with the same seed then returned 30% and 40% for the same
    measurement - a ten-point swing from sampling alone, on a figure the
    report quotes. A study about reproducibility cannot publish a number its
    own script does not reproduce.
    """
    data = _post_json(
        "http://localhost:11434/api/generate",
        {"model": model, "prompt": prompt, "stream": False,
         "options": {"num_predict": 350, "temperature": temperature}},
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
    lines = [f"{result['n_genes']} resistance genes were detected in this isolate."]
    for drug, p in result["predictions"].items():
        call = "resistant" if p["model"]["call"] == "R" else "susceptible"
        lines.append(
            f"\n{drug.capitalize()}: the model predicts {call} "
            f"(probability {p['model']['probability']}). "
            f"Rule-based assessment: {p['rule']['reason']}."
        )
        if not p["agreement"]:
            lines.append("The rule and the model disagree; interpret with care.")
    c = result["confidence"]
    lines.append(
        f"\nConfidence: {c['level']}. The training set contains "
        f"{c['n_similar_in_training']} isolates similar to this one."
    )
    lines.append(f"\n{DISCLAIMER}")
    return "\n".join(lines)


def generate_report(result: dict, backend: str = "template",
                    model: str | None = None, language: str = "English") -> str:
    """Produce the human-readable report. Falls back to the template on error."""
    if backend == "template":
        return _template_report(result)
    prompt = build_prompt(result, language)
    try:
        if backend == "ollama":
            return _ollama(prompt, model or "llama3.2:3b")
        if backend == "anthropic":
            return _anthropic(prompt, model or "claude-sonnet-4-5")
        raise ValueError(f"Unknown backend: {backend}")
    except Exception as error:                      # noqa: BLE001
        return (f"[LLM unavailable: {error}]\n\n" + _template_report(result))


def _mentions(text: str, gene: str) -> bool:
    """True if the gene name appears as a whole token (blaOXA != blaOXA-48)."""
    pattern = r"(?<![\w\-])" + re.escape(gene) + r"(?![\w\-])"
    return re.search(pattern, text, flags=re.IGNORECASE) is not None


NEGATION = r"\babsent\b|\bnot present\b|\bno\b|\blacks?\b|\bwithout\b|\bmissing\b"


def _described_as_absent(text: str, gene: str) -> bool:
    """True if every sentence naming the gene also carries a negation."""
    naming = [s for s in re.split(r"(?<=[.!?])\s+", text) if _mentions(s, gene)]
    return bool(naming) and all(
        re.search(NEGATION, s, flags=re.IGNORECASE) for s in naming)


# A drug appears in a report under whichever name the writer reached for.
# The check has to find the sentence whatever that name was, or it scores a
# report faithful for a call it never looked at.
DRUG_ALIASES = {
    "meropenem": ["meropenem"],
    "ciprofloxacin": ["ciprofloxacin", "cipro"],
    "gentamicin": ["gentamicin", "gentamycin"],
    "trimethoprim-sulfamethoxazole": [
        "trimethoprim-sulfamethoxazole", "trimethoprim/sulfamethoxazole",
        "trimethoprim and sulfamethoxazole", "trimethoprim", "sulfamethoxazole",
        "tmp-smx", "tmp/smx", "co-trimoxazole", "cotrimoxazole", "sxt",
    ],
}


def _drug_pattern(drug: str) -> re.Pattern:
    """Match any name this drug is commonly written under."""
    names = DRUG_ALIASES.get(drug, [drug])
    alternatives = "|".join(re.escape(n) for n in sorted(names, key=len, reverse=True))
    return re.compile(rf"(?<!\w)(?:{alternatives})(?!\w)", re.IGNORECASE)


# A model can state the call without the word "resistant": saying a drug "will
# not be effective" about an R prediction is the same claim. The negated forms
# have to be recognised and then removed before the susceptible patterns run.
# Without that removal "not expected to be effective" matched \beffective\b,
# was read as a susceptible call, and a report that agreed with an R prediction
# was reported as contradicting it.
SAYS_RESISTANT = re.compile(
    r"\bresistant\b"
    r"|\bineffective\b"
    r"|\b(?:not|never|unlikely to be|no longer)\b[^.!?]{0,30}?"
    r"\b(?:effective|work|works|susceptible|sensitive)\b",
    re.IGNORECASE)

# susceptib\w* rather than \bsusceptible\b: a report writing "the model
# predicts susceptibility" states the call just as plainly, and the word
# boundary after "susceptible" does not match the noun. One report in the
# twenty-isolate sample was scored as contradicting the model for that
# reason alone.
SAYS_SUSCEPTIBLE = re.compile(
    r"susceptib\w*|\beffective\b|\bsensitiv\w*", re.IGNORECASE)


def _states_resistant(window: str) -> bool:
    return bool(SAYS_RESISTANT.search(window))


def _states_susceptible(window: str) -> bool:
    """True only for a susceptible claim that is not inside a negated phrase."""
    return bool(SAYS_SUSCEPTIBLE.search(SAYS_RESISTANT.sub(" ", window)))


def check_faithfulness(report_text: str, result: dict,
                       vocabulary: list[str]) -> dict:
    """RQ4: does the report stay inside the facts it was given?

    Three separate things can go wrong, and lumping them together inflates
    the error rate:

    1. a gene that was never in the prompt at all  -> invention
    2. a gene the prompt listed as ABSENT, named as if it were there
    3. a gene the prompt listed as absent, correctly described as absent

    Only (1) and (2) are errors. (3) is the model doing its job.
    """
    present = set(result["genes_found"])

    shown, shown_absent = set(present), set()
    for pred in result["predictions"].values():
        for feature in pred.get("top_features", []):
            shown.add(feature["gene"])
            if not feature.get("present"):
                shown_absent.add(feature["gene"])

    mentioned = {g for g in vocabulary if _mentions(report_text, g)}
    unsupported = sorted(mentioned - shown)
    absent_mentioned = sorted(mentioned & shown_absent)
    absent_as_present = sorted(
        g for g in absent_mentioned if not _described_as_absent(report_text, g))

    # A drug is written under several names, and a window built from the
    # canonical spelling alone misses the sentence that discusses it. Earlier
    # versions of this check under-reported for exactly this reason: a report
    # saying "TMP-SMX will be effective" matched no window and was scored as
    # faithful.
    call_errors, not_discussed = [], []
    for drug, p in result["predictions"].items():
        pattern = _drug_pattern(drug)
        window = " ".join(s for s in re.split(r"(?<=[.!?])\s+", report_text)
                          if pattern.search(s))
        if not window:
            not_discussed.append(drug)
        said_r, said_s = _states_resistant(window), _states_susceptible(window)
        expected_r = p["model"]["call"] == "R"
        if window and ((expected_r and said_s and not said_r) or
                       (not expected_r and said_r and not said_s)):
            call_errors.append(drug)

    level = result.get("confidence", {}).get("level", "")
    level_stated = bool(level) and bool(
        re.search(rf"\b{re.escape(level)}\b", report_text, re.IGNORECASE))

    return {
        "genes_mentioned": len(mentioned),
        "unsupported_genes": unsupported,
        "absent_genes_stated_as_present": absent_as_present,
        "absent_genes_correctly_negated": sorted(
            set(absent_mentioned) - set(absent_as_present)),
        "error_rate": round(
            (len(unsupported) + len(absent_as_present)) / max(len(mentioned), 1), 3),
        "call_mismatches": call_errors,
        "drugs_not_discussed": not_discussed,
        "confidence_level_stated": level_stated,
        "disclaimer_present": DISCLAIMER[:30].lower() in report_text.lower(),
    }