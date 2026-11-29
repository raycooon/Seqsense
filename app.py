"""SeqSense — a DNA sequence analysis toolkit.

Streamlit entry point.

The page provides branding, the project roadmap, an environment check and a demo
of the analysis available so far. This file calls functions from the ``src``
package and lays out their results. No biological calculation is written here,
so the user interface stays separate from the analysis code.
"""

import platform
from pathlib import Path

import Bio
import streamlit as st
from Bio.Seq import Seq

from src.frequency_plot import build_frequency_bar_chart
from src.nucleotide_analysis import analyse_nucleotide_frequency
from src.sequence_loader import SequenceLoadingError, load_sequence_from_path
from src.sequence_validator import SequenceValidationError

APP_VERSION = "0.1.0"
EXAMPLE_SEQUENCE_PATH = Path("data/example.fasta")

# st.set_page_config must be the first Streamlit command in the script.
st.set_page_config(
    page_title="SeqSense — DNA sequence analysis",
    page_icon="🧬",
    layout="wide",
)

# A little CSS keeps the page closer to a scientific tool than the default
# Streamlit template. Keep this small and easy to maintain.
st.markdown(
    """
    <style>
      .block-container { padding-top: 2.5rem; max-width: 1100px; }
      .seqsense-brand { font-size: 2.1rem; font-weight: 700; letter-spacing: -0.02em; }
      .seqsense-brand span { color: #2E7D6F; }
      .seqsense-tagline { color: #5A6673; margin-top: -0.1rem; }
    </style>
    """,
    unsafe_allow_html=True,
)

# --- Header -----------------------------------------------------------------
st.markdown(
    '<div class="seqsense-brand">🧬 Seq<span>Sense</span></div>',
    unsafe_allow_html=True,
)
st.markdown(
    '<div class="seqsense-tagline">A small, readable toolkit for DNA sequence '
    "analysis — built with Python, Biopython and Streamlit.</div>",
    unsafe_allow_html=True,
)

st.divider()

# --- Roadmap (sidebar) ------------------------------------------------------
# The roadmap is a plain list of (phase number, title, status). Rendering it
# from data keeps the sidebar honest as each phase is completed.
PHASES = [
    ("1", "Project foundation", "done"),
    ("2", "Sequence input and validation", "done"),
    ("3", "Nucleotide frequency analysis", "done"),
    ("4", "GC content analysis", "next"),
    ("5", "Reverse complement", "planned"),
    ("6", "Open reading frame detection", "planned"),
    ("7", "Streamlit interface", "planned"),
    ("8", "Export and reporting", "planned"),
    ("9", "Testing and optimisation", "planned"),
    ("10", "Documentation and finalisation", "planned"),
]

STATUS_ICONS = {"done": "✅", "next": "▶️", "planned": "·"}

with st.sidebar:
    st.header("Project roadmap")
    st.caption(f"Version {APP_VERSION} — Phase 3 of 10")
    for number, title, status in PHASES:
        st.markdown(f"{STATUS_ICONS[status]} **Phase {number}** — {title}")
    st.divider()
    st.caption(
        "Analysis features are added one phase at a time, so this page will "
        "grow as the project does."
    )

# --- Environment check (main area) -----------------------------------------
st.subheader("Environment check")
st.write(
    "This page confirms that the Python, Biopython and Streamlit installation "
    "works inside the project virtual environment."
)

python_column, biopython_column, streamlit_column = st.columns(3)
python_column.metric("Python", platform.python_version())
biopython_column.metric("Biopython", Bio.__version__)
streamlit_column.metric("Streamlit", st.__version__)

# A real Biopython call, shown on screen. This is a smoke test of the library,
# not an analysis of any user sequence (sequence input arrives in Phase 2).
demo_sequence = "ATGCGT"
try:
    demo_reverse_complement = str(Seq(demo_sequence).reverse_complement())
except Exception as error:  # never hide a broken installation
    st.error(f"Biopython smoke test failed: {error}")
else:
    with st.expander("Biopython smoke test"):
        st.write(
            "`Seq(...).reverse_complement()` should turn the short sequence "
            f"**{demo_sequence}** into **{demo_reverse_complement}**."
        )
        st.code(
            "from Bio.Seq import Seq\n"
            f'Seq("{demo_sequence}").reverse_complement()  # -> "{demo_reverse_complement}"',
            language="python",
        )

# --- Phase 3 demo: nucleotide frequency -------------------------------------
# The page only calls the src modules and lays out their results; every count
# and percentage is calculated in src/nucleotide_analysis.py.
st.subheader("Nucleotide frequency")
st.write(
    "Phase 3 counts each base in a validated sequence and reports its share of "
    "the sequence. This demo uses the bundled example FASTA record."
)

try:
    example_sequence = load_sequence_from_path(EXAMPLE_SEQUENCE_PATH)
    example_analysis = analyse_nucleotide_frequency(example_sequence.sequence)
except (SequenceLoadingError, SequenceValidationError) as error:
    # Never hide a broken example file behind an empty table.
    st.error(f"Could not analyse {EXAMPLE_SEQUENCE_PATH}: {error}")
else:
    table_column, chart_column = st.columns([1, 1.3])
    with table_column:
        st.metric("Sequence length", f"{example_analysis.length} nt")
        st.dataframe(example_analysis.to_dataframe(), hide_index=True)
    with chart_column:
        st.pyplot(
            build_frequency_bar_chart(
                example_analysis,
                title=f"{example_sequence.identifier} — nucleotide frequency",
            )
        )
    st.caption(
        "Percentages are shares of the full sequence length. Ambiguous IUPAC "
        "codes are counted on their own, so they never inflate an A, C, G or T "
        "total."
    )

# --- What this phase delivers ----------------------------------------------
st.subheader("What works so far")
st.markdown(
    """
- `src/sequence_loader.py` — reads FASTA, TXT and pasted input into one `DNASequence` object
- `src/sequence_validator.py` — cleans whitespace/case, accepts the IUPAC DNA alphabet, reports bad characters with positions
- `src/nucleotide_analysis.py` — A/T/G/C counts, percentages, separate ambiguity-code counts, pandas frequency table
- `src/frequency_plot.py` — Matplotlib bar chart of the base counts
- Pinned dependencies in `requirements.txt`
- Example FASTA record in `data/example.fasta`
- Automated tests: `python -m pytest tests` (143 tests)
- This Streamlit page, launched with `streamlit run app.py`
"""
)

with st.expander("Try the analysis in Python"):
    st.code(
        "from src.sequence_loader import load_sequence_from_path\n"
        "from src.nucleotide_analysis import analyse_nucleotide_frequency\n"
        "\n"
        'sequence = load_sequence_from_path("data/example.fasta")\n'
        "analysis = analyse_nucleotide_frequency(sequence.sequence)\n"
        "print(analysis.length, analysis.counts)\n"
        "print(analysis.to_dataframe())",
        language="python",
    )

st.info(
    "Phase 4 adds GC content analysis, including a sliding-window plot. "
    "Upload controls arrive with the full interface in Phase 7."
)
