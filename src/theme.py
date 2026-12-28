"""Visual theme for the Streamlit application.

The point of the styling is to say "this is a genomics tool" before anyone
reads a word, and then to get out of the way. Two rules hold everything else
together:

1. Decoration never sits behind data. The page background carries a faint
   double-helix weave; every piece of content sits on an opaque white card on
   top of it, so no table, chart or paragraph is ever read through a pattern.
2. Colour means what it means elsewhere in the project. Blue is the NCBI
   dataset, orange is EBI, and they are the same two values the figures use
   (src/figures.py). A third accent would start a new vocabulary.

Keeping it in one module means the whole look can be removed by deleting one
call, and the application file stays about the analysis.
"""

import streamlit as st

# The figure palette, repeated here rather than imported: figures.py pulls in
# matplotlib, and the app should not need a plotting backend to draw a border.
BLUE = "#257de0"
ORANGE = "#f47230"
INK = "#191919"
INK_SOFT = "#5f6368"
LINE = "#e4e7ec"
PAGE = "#f4f7fb"

# A tile of two strands and their rungs, 160 x 80, repeated across the page.
# Drawn at a low opacity: at full strength it competes with the text, and the
# cards that sit on top of it would look like patches rather than paper.
_WEAVE = (
    "data:image/svg+xml;utf8,"
    "%3Csvg xmlns='http://www.w3.org/2000/svg' width='160' height='80' "
    "viewBox='0 0 160 80'%3E"
    "%3Cg fill='none' stroke='%23257de0' stroke-opacity='0.30' "
    "stroke-width='1.5'%3E"
    "%3Cpath d='M0 20 C 40 0, 40 60, 80 40 C 120 20, 120 80, 160 60'/%3E"
    "%3Cpath d='M0 60 C 40 80, 40 20, 80 40 C 120 60, 120 0, 160 20'/%3E"
    "%3C/g%3E"
    "%3Cg stroke='%23f47230' stroke-opacity='0.24' stroke-width='1.3'%3E"
    "%3Cline x1='20' y1='26' x2='20' y2='54'/%3E"
    "%3Cline x1='40' y1='21' x2='40' y2='59'/%3E"
    "%3Cline x1='60' y1='28' x2='60' y2='52'/%3E"
    "%3Cline x1='100' y1='26' x2='100' y2='54'/%3E"
    "%3Cline x1='120' y1='21' x2='120' y2='59'/%3E"
    "%3Cline x1='140' y1='28' x2='140' y2='52'/%3E"
    "%3C/g%3E"
    "%3C/svg%3E"
)

# A single strand for the sidebar foot. The sidebar holds no data, so this one
# can be read as an illustration rather than a texture.
_STRAND = (
    "data:image/svg+xml;utf8,"
    "%3Csvg xmlns='http://www.w3.org/2000/svg' width='300' height='120' "
    "viewBox='0 0 300 120'%3E"
    "%3Cg fill='none' stroke='%23257de0' stroke-opacity='0.30' "
    "stroke-width='2'%3E"
    "%3Cpath d='M0 30 C 75 0, 75 90, 150 60 C 225 30, 225 120, 300 90'/%3E"
    "%3Cpath d='M0 90 C 75 120, 75 30, 150 60 C 225 90, 225 0, 300 30'/%3E"
    "%3C/g%3E"
    "%3Cg stroke='%23f47230' stroke-opacity='0.28' stroke-width='1.8'%3E"
    "%3Cline x1='37' y1='40' x2='37' y2='80'/%3E"
    "%3Cline x1='75' y1='31' x2='75' y2='89'/%3E"
    "%3Cline x1='112' y1='40' x2='112' y2='80'/%3E"
    "%3Cline x1='187' y1='40' x2='187' y2='80'/%3E"
    "%3Cline x1='225' y1='31' x2='225' y2='89'/%3E"
    "%3Cline x1='262' y1='40' x2='262' y2='80'/%3E"
    "%3C/g%3E"
    "%3C/svg%3E"
)

_CSS = """
<style>
/* ---- page ------------------------------------------------------------ */
/* The weave lives here and nowhere else. Everything readable is given an
   opaque surface below, so the pattern is always behind paper, never behind
   a sentence. */
[data-testid="stAppViewContainer"] {
    background-color: PAGE_BG;
    background-image: url("WEAVE_URL");
    background-size: 112px auto;
}
[data-testid="stHeader"] { background: transparent; }

[data-testid="stAppViewContainer"] .block-container {
    background: #ffffff;
    border: 1px solid LINE_C;
    border-radius: 14px;
    padding: 2.1rem 2.4rem 3rem;
    /* Side margins are the whole reason the background exists: without them
       the card covers the page edge to edge and the weave is never seen. */
    max-width: 1560px;
    width: calc(100% - 2.6rem);
    margin: 1.4rem auto 2.6rem;
    box-shadow: 0 1px 3px rgba(16,24,40,0.04), 0 8px 24px rgba(16,24,40,0.05);
}

/* ---- masthead -------------------------------------------------------- */
.brc-head {
    position: relative;
    border-left: 4px solid BLUE_C;
    border-radius: 0 12px 12px 0;
    padding: 1.15rem 1.3rem 1.2rem 1.1rem;
    margin: 0 0 1.4rem;
    /* The white ramp keeps the text on paper and lets the strands surface
       only in the empty right-hand third, where nothing has to be read. */
    background-image:
        linear-gradient(90deg, #ffffff 0%, #ffffff 46%,
                        rgba(255,255,255,0.72) 66%,
                        rgba(255,255,255,0.35) 100%),
        url("WEAVE_URL");
    background-size: auto, 200px auto;
    background-position: center, right center;
    border-top: 1px solid rgba(37,125,224,0.13);
    border-right: 1px solid rgba(37,125,224,0.13);
    border-bottom: 1px solid rgba(37,125,224,0.13);
}
.brc-glyph { display: block; width: 34px; height: 34px;
             margin: 0 0 0.55rem; opacity: 0.95; }
.brc-head h1 {
    font-size: 2.05rem; font-weight: 700; letter-spacing: -0.02em;
    margin: 0; color: INK_C; line-height: 1.15;
}
.brc-head p { margin: 0.35rem 0 0; color: INK_SOFT_C; font-size: 0.95rem; }
.brc-tags { margin: 0.75rem 0 0.2rem; }
.brc-tag {
    display: inline-block; margin: 0 0.4rem 0.4rem 0;
    padding: 0.16rem 0.6rem; border-radius: 999px;
    font-size: 0.74rem; font-weight: 600; letter-spacing: 0.02em;
    border: 1px solid;
}
.brc-tag.sp { color: BLUE_C; border-color: rgba(37,125,224,0.35);
              background: rgba(37,125,224,0.07); font-style: italic; }
.brc-tag.ds { color: ORANGE_C; border-color: rgba(244,114,48,0.35);
              background: rgba(244,114,48,0.07); }

/* ---- metrics --------------------------------------------------------- */
/* Boxed so the four read as one instrument panel rather than four stray
   numbers, and so the eye finds them before the prose. */
[data-testid="stMetric"] {
    background: #fcfdff;
    border: 1px solid LINE_C;
    border-top: 2px solid rgba(37,125,224,0.5);
    border-radius: 10px;
    padding: 0.7rem 0.9rem 0.8rem;
    transition: border-color 140ms ease, box-shadow 140ms ease;
}
[data-testid="stMetric"]:hover {
    border-color: rgba(37,125,224,0.45);
    box-shadow: 0 2px 10px rgba(37,125,224,0.09);
}
[data-testid="stMetricLabel"] p {
    font-size: 0.74rem !important; font-weight: 600 !important;
    letter-spacing: 0.04em; text-transform: uppercase;
    color: INK_SOFT_C !important;
}

/* ---- gene chips ------------------------------------------------------ */
/* Gene names are the input to every number on the page, so they are given a
   monospace chip: a reader can pick one out of a row at a glance, which is
   the whole reason the list is there. */
.brc-genes code {
    background: rgba(37,125,224,0.07);
    border: 1px solid rgba(37,125,224,0.20);
    color: #19467e;
    border-radius: 6px;
    padding: 0.12rem 0.44rem;
    font-size: 0.82rem;
    transition: background 120ms ease;
}
.brc-genes code:hover { background: rgba(37,125,224,0.16); }
.brc-genes .brc-none { color: INK_SOFT_C; font-style: italic; }
.brc-row { display: flex; gap: 0.7rem; align-items: baseline;
           padding: 0.3rem 0; border-bottom: 1px dashed rgba(0,0,0,0.055); }
.brc-row:last-child { border-bottom: none; }
.brc-drug { min-width: 15.5rem; font-weight: 600; color: INK_C;
            font-size: 0.92rem; }
.brc-row.other .brc-drug { font-weight: 500; color: INK_SOFT_C; }

/* ---- section headings ------------------------------------------------ */
h2, h3 { letter-spacing: -0.01em; }
[data-testid="stHeadingWithActionElements"] h2 { padding-left: 0.65rem;
    border-left: 3px solid rgba(244,114,48,0.65); }

/* ---- sidebar --------------------------------------------------------- */
[data-testid="stSidebar"] {
    background: #fbfcfe;
    border-right: 1px solid LINE_C;
}
[data-testid="stSidebar"] [data-testid="stSidebarUserContent"] {
    padding-bottom: 7rem;
    background-image: url("STRAND_URL");
    background-repeat: no-repeat;
    background-position: center bottom 1.2rem;
    background-size: 86% auto;
}
[data-testid="stSidebar"] h2 { font-size: 1.05rem; letter-spacing: 0.01em;
    text-transform: uppercase; color: INK_SOFT_C; }

/* ---- tables and charts stay plain ------------------------------------ */
/* Deliberately untouched: a styled table invites the reader to look at the
   styling. These two carry the result and are left alone. */
[data-testid="stDataFrame"] { border-radius: 8px; }

/* ---- tabs ------------------------------------------------------------ */
.stTabs [data-baseweb="tab-list"] { gap: 0.2rem; }
.stTabs [data-baseweb="tab"] { font-size: 0.9rem; }
</style>
"""


_GLYPH = (
    "%3Csvg xmlns='http://www.w3.org/2000/svg' width='46' height='46' "
    "viewBox='0 0 46 46'%3E"
    "%3Cg fill='none' stroke='%23257de0' stroke-width='2.4' "
    "stroke-linecap='round'%3E"
    "%3Cpath d='M14 5 C 14 15, 32 17, 32 23 C 32 29, 14 31, 14 41'/%3E"
    "%3Cpath d='M32 5 C 32 15, 14 17, 14 23 C 14 29, 32 31, 32 41'/%3E"
    "%3C/g%3E"
    "%3Cg stroke='%23f47230' stroke-width='2' stroke-linecap='round'%3E"
    "%3Cline x1='16' y1='12' x2='30' y2='12'/%3E"
    "%3Cline x1='19' y1='17.5' x2='27' y2='17.5'/%3E"
    "%3Cline x1='19' y1='28.5' x2='27' y2='28.5'/%3E"
    "%3Cline x1='16' y1='34' x2='30' y2='34'/%3E"
    "%3C/g%3E"
    "%3C/svg%3E"
)


def _masthead(subtitle: str) -> str:
    return (
        '<div class="brc-head">'
        '<img class="brc-glyph" alt="" '
        'src="data:image/svg+xml;utf8,' + _GLYPH + '">'
        '<h1>Beyond the Resistance Catalog</h1>'
        '<p>' + subtitle + '</p>'
        '<div class="brc-tags">'
        '<span class="brc-tag sp">Klebsiella pneumoniae</span>'
        '<span class="brc-tag ds">6,424 isolates</span>'
        '<span class="brc-tag ds">2 datasets</span>'
        '<span class="brc-tag ds">4 antibiotics</span>'
        '<span class="brc-tag ds">lineage-grouped split</span>'
        '</div></div>'
    )


def apply(subtitle: str) -> None:
    """Inject the stylesheet and draw the masthead."""
    css = (_CSS
           .replace("PAGE_BG", PAGE)
           .replace("WEAVE_URL", _WEAVE)
           .replace("STRAND_URL", _STRAND)
           .replace("LINE_C", LINE)
           .replace("BLUE_C", BLUE)
           .replace("ORANGE_C", ORANGE)
           .replace("INK_SOFT_C", INK_SOFT)
           .replace("INK_C", INK))
    st.markdown(css, unsafe_allow_html=True)
    st.markdown(_masthead(subtitle), unsafe_allow_html=True)


def gene_rows(rows: list[tuple[str, list[str]]], other: list[str]) -> str:
    """One line per antibiotic, its causal genes as chips, then the rest."""
    out = ['<div class="brc-genes">']
    for drug, genes in rows:
        chips = ("".join("<code>" + g + "</code> " for g in genes)
                 if genes else '<span class="brc-none">none found</span>')
        out.append('<div class="brc-row"><span class="brc-drug">' + drug
                   + '</span><span>' + chips + '</span></div>')
    if other:
        chips = "".join("<code>" + g + "</code> " for g in other)
        out.append('<div class="brc-row other"><span class="brc-drug">'
                   'No known mechanism against these four</span>'
                   '<span>' + chips + '</span></div>')
    out.append("</div>")
    return "".join(out)
