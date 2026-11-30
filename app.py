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
from src.gc_analysis import analyse_gc_content
from src.gc_plot import build_gc_profile_chart
from src.nucleotide_analysis import analyse_nucleotide_frequency
from src.sequence_loader import (
    SequenceLoadingError,
    load_pasted_sequences,
    load_sequence_from_path,
    load_sequences_from_file_bytes,
)
from src.sequence_transformations import transform_sequence
from src.sequence_validator import SequenceValidationError

APP_VERSION = "0.1.0"
EXAMPLE_SEQUENCE_PATH = Path("data/example.fasta")


def active_chart_theme() -> str:
    """Return the theme the charts should be drawn for, "light" or "dark".

    Streamlit infers the theme type from the page background and exposes it on
    ``st.context.theme``. It is ``None`` on the first run of a session (before
    the browser reports its colour scheme), so light is the fallback. The
    charts themselves stay free of Streamlit imports; the page passes the name
    down to them.
    """
    theme_type = getattr(st.context.theme, "type", None)
    return theme_type if theme_type in ("light", "dark") else "light"

# st.set_page_config must be the first Streamlit command in the script.
st.set_page_config(
    page_title="SeqSense — DNA sequence analysis",
    page_icon="🧬",
    layout="wide",
)

# A little CSS keeps the page closer to a scientific tool than the default
# Streamlit template. Keep this small and easy to maintain.
#
# The tagline inherits Streamlit's text colour instead of using a fixed grey, so
# it stays readable in both the light and the dark theme. The reduced opacity
# keeps the muted look of the original #5A6673 without hard-coding a colour that
# only works on a white page.
st.markdown(
    """
    <style>
      .block-container { padding-top: 2.5rem; max-width: 1100px; }
      .seqsense-brand { font-size: 2.1rem; font-weight: 700; letter-spacing: -0.02em; }
      .seqsense-brand span { color: #2E7D6F; }
      .seqsense-tagline { color: inherit; opacity: 0.75; margin-top: -0.1rem; }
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

# --- DNA sequence input -----------------------------------------------------
# This section only collects text or uploaded bytes and hands them to
# src/sequence_loader.py. Validation and all biological work stay out of the
# interface; the loader raises the same Phase 2 errors used everywhere else.
st.subheader("DNA Sequence Input")
st.write(
    "Paste a sequence or upload a FASTA/TXT file, then choose **Analyse "
    "Sequence**. Until a sequence is submitted, the analyses below use the "
    "bundled example record."
)

# The submitted records live in session state so widget interactions (choosing
# a record, moving a slider, switching tabs) do not throw the sequence away.
if "custom_records" not in st.session_state:
    st.session_state.custom_records = []

INPUT_PASTE = "Paste sequence"
INPUT_FASTA = "Upload FASTA (.fasta, .fa, .fna)"
INPUT_TXT = "Upload TXT (.txt)"

input_method = st.radio(
    "Input method",
    (INPUT_PASTE, INPUT_FASTA, INPUT_TXT),
    horizontal=True,
)

# A form makes the submit button read the current text area or upload, even
# if the browser has not committed the field on its own yet. The radio stays
# outside so switching input methods still redraws the matching control.
with st.form("sequence_input", border=False):
    if input_method == INPUT_PASTE:
        pasted_text = st.text_area(
            "Paste a DNA sequence",
            placeholder="For example: ATGCCA",
            height=120,
        )
        uploaded_file = None
    elif input_method == INPUT_FASTA:
        pasted_text = ""
        uploaded_file = st.file_uploader(
            "Choose a FASTA file", type=["fasta", "fa", "fna"]
        )
    else:
        pasted_text = ""
        uploaded_file = st.file_uploader("Choose a TXT file", type=["txt"])

    submitted = st.form_submit_button("Analyse Sequence", type="primary")

if submitted:
    try:
        if input_method == INPUT_PASTE:
            records = load_pasted_sequences(pasted_text)
        elif uploaded_file is None:
            raise SequenceLoadingError(
                "Choose a file to upload before analysing."
            )
        else:
            records = load_sequences_from_file_bytes(
                uploaded_file.getvalue(), uploaded_file.name
            )
    except (SequenceLoadingError, SequenceValidationError) as error:
        # On failure the previous selection stays active, so a bad edit never
        # wipes the analyses the reader was looking at.
        st.error(f"Could not analyse the sequence: {error}")
    else:
        st.session_state.custom_records = list(records)
        # A new file may use different identifiers, so reset the record
        # selector instead of leaving a stale choice behind.
        st.session_state.pop("record_choice", None)
        st.success(
            f"Loaded {len(records)} sequence"
            f"{'s' if len(records) != 1 else ''}."
        )

# Show which submitted record is active. The bundled example is only the
# fallback when nothing has been submitted yet.
custom_records = st.session_state.custom_records
if custom_records:
    if len(custom_records) > 1:
        record_labels = [
            f"Record {position}: {record.identifier} ({record.length} nt)"
            for position, record in enumerate(custom_records, start=1)
        ]
        chosen_label = st.selectbox(
            "Sequence record",
            record_labels,
            key="record_choice",
            help="This file contains several records. Choose the one to analyse.",
        )
        active_sequence = custom_records[record_labels.index(chosen_label)]
    else:
        active_sequence = custom_records[0]

    st.metric("Selected sequence length", f"{active_sequence.length} nt")
    st.caption(
        f"**{active_sequence.identifier}** — {active_sequence.description} "
        f"({active_sequence.source_format.upper()} input)"
    )
    st.code(active_sequence.sequence, language=None)
else:
    st.caption(
        "No custom sequence submitted yet — the analyses below use the bundled "
        "example record."
    )
    try:
        active_sequence = load_sequence_from_path(EXAMPLE_SEQUENCE_PATH)
    except (SequenceLoadingError, SequenceValidationError) as error:
        # Never hide a broken example file behind an empty table.
        active_sequence = None
        example_error = error

st.divider()

# --- Roadmap (sidebar) ------------------------------------------------------
# The roadmap is a plain list of (phase number, title, status). Rendering it
# from data keeps the sidebar honest as each phase is completed.
PHASES = [
    ("1", "Project foundation", "done"),
    ("2", "Sequence input and validation", "done"),
    ("3", "Nucleotide frequency analysis", "done"),
    ("4", "GC content analysis", "done"),
    ("5", "Reverse complement", "done"),
    ("6", "Open reading frame detection", "next"),
    ("7", "Streamlit interface", "planned"),
    ("8", "Export and reporting", "planned"),
    ("9", "Testing and optimisation", "planned"),
    ("10", "Documentation and finalisation", "planned"),
]

STATUS_ICONS = {"done": "✅", "next": "▶️", "planned": "·"}

with st.sidebar:
    st.header("Project roadmap")
    st.caption(f"Version {APP_VERSION} — Phase 5 of 10")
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
    "Phase 3 counts each base in the active sequence and reports its share of "
    "the sequence. The active sequence is the one submitted above, or the "
    "bundled example before anything is submitted."
)

if active_sequence is None:
    # Only reachable when the bundled example file is missing or broken.
    st.error(f"Could not analyse {EXAMPLE_SEQUENCE_PATH}: {example_error}")
else:
    active_frequency = analyse_nucleotide_frequency(active_sequence.sequence)
    # Match the page theme so the charts never render a white card on a dark
    # background. See src/chart_theme.py.
    chart_theme = active_chart_theme()

    table_column, chart_column = st.columns([1, 1.3])
    with table_column:
        st.metric("Sequence length", f"{active_frequency.length} nt")
        st.dataframe(active_frequency.to_dataframe(), hide_index=True)
    with chart_column:
        st.pyplot(
            build_frequency_bar_chart(
                active_frequency,
                title=f"{active_sequence.identifier} — nucleotide frequency",
                theme=chart_theme,
            )
        )
    st.caption(
        "Percentages are shares of the full sequence length. Ambiguous IUPAC "
        "codes are counted on their own, so they never inflate an A, C, G or T "
        "total."
    )

    # --- Phase 4 demo: GC content ------------------------------------------
    # Every number on screen comes from src/gc_analysis.py; the page only
    # chooses the window settings and lays the results out.
    st.subheader("GC content")
    st.write(
        "GC content is the share of guanine (G) and cytosine (C) among the four "
        "canonical bases. The sliding window below shows how that share changes "
        "along the sequence."
    )

    window_control, step_control = st.columns(2)
    window_size = window_control.slider(
        "Window size (nt)",
        min_value=1,
        max_value=active_frequency.length,
        value=min(20, active_frequency.length),
        help="Number of nucleotides measured in each window.",
    )
    step_size = step_control.slider(
        "Step size (nt)",
        min_value=1,
        max_value=window_size,
        value=min(10, window_size),
        help=(
            "Nucleotides between consecutive window starts. A step smaller "
            "than the window makes the windows overlap."
        ),
    )

    active_gc = analyse_gc_content(
        active_sequence.sequence, window_size=window_size, step_size=step_size
    )

    gc_metric, count_metric, window_metric = st.columns(3)
    gc_metric.metric(
        "Overall GC content",
        (
            "undefined"
            if active_gc.gc_percentage is None
            else f"{active_gc.gc_percentage:.2f} %"
        ),
        help=(
            "G + C divided by A + T + G + C. Ambiguous IUPAC codes are left "
            "out of the denominator."
        ),
    )
    count_metric.metric(
        "G + C bases", f"{active_gc.gc_count} of {active_gc.canonical_count} nt"
    )
    window_metric.metric("Windows analysed", str(len(active_gc.windows)))

    st.pyplot(
        build_gc_profile_chart(
            active_gc,
            title=(
                f"{active_sequence.identifier} — GC content "
                f"(window {window_size} nt, step {step_size} nt)"
            ),
            theme=chart_theme,
        )
    )

    if active_gc.undefined_windows:
        st.warning(
            f"{len(active_gc.undefined_windows)} window(s) contain no canonical "
            "bases. Their GC content is undefined, so they appear as gaps in "
            "the chart rather than as 0 %."
        )

    st.caption(
        "GC content uses A + T + G + C as its denominator, so ambiguous codes "
        "never count towards it. Window positions are 0-based starts with an "
        "exclusive end, and only full-length windows are reported."
    )

    with st.expander("Window values"):
        st.dataframe(active_gc.to_dataframe(), hide_index=True)

    # --- Phase 5 demo: reverse complement ----------------------------------
    # The base-pairing rules and the Biopython calls live in
    # src/sequence_transformations.py; the page only displays the strings.
    st.subheader("Reverse complement")
    st.write(
        "DNA is double-stranded: A pairs with T and G pairs with C. The "
        "complement is the partner strand written in the same order, and the "
        "reverse complement is that partner strand read 5' to 3' the other "
        "way — the standard way to write the second strand."
    )

    active_transformation = transform_sequence(active_sequence.sequence)

    original_tab, complement_tab, reverse_tab = st.tabs(
        ["Original", "Complement", "Reverse complement"]
    )
    with original_tab:
        st.caption("The example sequence after cleaning and validation.")
        st.code(active_transformation.original, language=None)
    with complement_tab:
        st.caption("A pairs with T, G pairs with C; the order is unchanged.")
        st.code(active_transformation.complement, language=None)
    with reverse_tab:
        st.caption(
            "The same partner strand read in the opposite direction, and the "
            "form usually shown for the second strand of a double helix."
        )
        st.code(active_transformation.reverse_complement, language=None)

    st.caption(
        "Lowercase input is uppercased, so the output always uses one format. "
        "IUPAC ambiguity codes are complemented too (R↔Y, K↔M, B↔V, D↔H, "
        "S, W and N pair with themselves) rather than being resolved into a "
        "specific base."
    )

# --- What this phase delivers ----------------------------------------------
st.subheader("What works so far")
st.markdown(
    """
- `src/sequence_loader.py` — reads FASTA, TXT and pasted input into one `DNASequence` object
- `src/sequence_validator.py` — cleans whitespace/case, accepts the IUPAC DNA alphabet, reports bad characters with positions
- `src/nucleotide_analysis.py` — A/T/G/C counts, percentages, separate ambiguity-code counts, pandas frequency table
- `src/frequency_plot.py` — Matplotlib bar chart of the base counts
- `src/gc_analysis.py` — overall GC and a configurable sliding-window GC profile
- `src/gc_plot.py` — Matplotlib line chart of GC content along the sequence
- `src/chart_theme.py` — light/dark palettes shared by both charts
- `src/sequence_transformations.py` — complement and reverse complement via Biopython
- Interactive input on this page — paste, FASTA upload or TXT upload, with multi-record selection
- Pinned dependencies in `requirements.txt`
- Example FASTA record in `data/example.fasta`
- Automated tests: `python -m pytest tests` (315 tests)
- This Streamlit page, launched with `streamlit run app.py`
"""
)

with st.expander("Try the analysis in Python"):
    st.code(
        "from src.sequence_loader import load_sequence_from_path\n"
        "from src.nucleotide_analysis import analyse_nucleotide_frequency\n"
        "from src.gc_analysis import analyse_gc_content\n"
        "\n"
        'sequence = load_sequence_from_path("data/example.fasta")\n'
        "analysis = analyse_nucleotide_frequency(sequence.sequence)\n"
        "print(analysis.length, analysis.counts)\n"
        "print(analysis.to_dataframe())\n"
        "\n"
        "gc = analyse_gc_content(sequence.sequence, window_size=20, step_size=10)\n"
        "print(gc.gc_percentage)\n"
        "print(gc.to_dataframe())",
        language="python",
    )

st.info("Phase 6 adds open reading frame detection.")
