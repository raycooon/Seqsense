"""SeqSense — a DNA sequence analysis toolkit.

Streamlit entry point.

The page is a thin presentation layer: it collects input, calls the ``src``
analysis modules, and lays their results out. No biological calculation is
written here, so the interface can be restyled without touching the science.

Design
------
The approved visual direction is Swiss research editorial: warm paper, a
full-width editorial masthead, Instrument Serif headings, IBM Plex Sans prose
and IBM Plex Mono for DNA and coordinates. The sequence editor is a dark
botanical surface above a quiet horizontal analysis navigation. Charts sit
directly on the paper with transparent backgrounds.

Layout
------
The editor stays visible above seven tabs: overview of the active record,
nucleotide frequency, GC content, reverse complement, ORF detection, the ORF
validation panel, and export/report downloads. The application uses the full
workspace width; there is no sidebar.
"""

from html import escape
from pathlib import Path

import streamlit as st

from src.export_data import (
    fasta_complement,
    fasta_orf_nucleotides,
    fasta_orf_proteins,
    fasta_original_sequence,
    fasta_reverse_complement,
    gc_content_csv,
    nucleotide_frequency_csv,
    orf_results_csv,
    safe_filename_stem,
)
from src.frequency_plot import build_frequency_bar_chart
from src.gc_analysis import analyse_gc_content
from src.gc_plot import build_gc_profile_chart
from src.nucleotide_analysis import analyse_nucleotide_frequency
from src.orf_analysis import detect_orfs
from src.orf_plot import build_orf_map_chart
from src.orf_testing import run_orf_test_cases
from src.report_generator import build_pdf_report
from src.sequence_loader import (
    DNASequence,
    SequenceLoadingError,
    load_pasted_sequences,
    load_sequence_from_path,
    load_sequences_from_file_bytes,
)
from src.sequence_transformations import transform_sequence
from src.sequence_validator import SequenceValidationError

EXAMPLE_SEQUENCE_PATH = Path("data/example.fasta")

INPUT_PASTE = "Paste sequence"
INPUT_FASTA = "Upload FASTA (.fasta, .fa, .fna)"
INPUT_TXT = "Upload TXT (.txt)"

SOURCE_LABELS = {
    "pasted": "Pasted sequence",
    "fasta": "FASTA upload",
    "txt": "TXT upload",
}

#: The page and its charts are locked to the light editorial palette in
#: ``.streamlit/config.toml``. Keeping the name here means every chart receives
#: the same explicit palette instead of inferring the browser theme.
APP_CHART_THEME = "light"

TAB_LABELS = [
    "Overview",
    "Nucleotide Frequency",
    "GC Content",
    "Reverse Complement",
    "ORF Detection",
    "ORF Validation",
    "Export & Reports",
]

def active_chart_theme() -> str:
    """Return the chart theme the page is drawn for."""
    return APP_CHART_THEME


def inject_styles() -> None:
    """Add the editorial typography, palette and component styling.

    Streamlit has no component-level theme file, so this stylesheet covers the
    parts that make the page feel like designed research software: a paper
    surface, a full-width masthead, a dark sequence editor, flat hairline panels
    and a quiet tab navigation. It adds no package and no client-side script.
    """
    st.markdown(
        r"""
        <style>
          @import url('https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:ital,wght@0,400;0,500;1,400&family=IBM+Plex+Sans:ital,wght@0,400;0,500;0,600;1,400&family=Instrument+Serif:ital@0;1&display=swap');

          :root {
            --ss-paper: #F5F2E9;
            --ss-paper-deep: #EFECE2;
            --ss-deep: #14291D;
            --ss-ink: #19251D;
            --ss-muted: #667267;
            --ss-accent: #A3B895;
            --ss-forest: #536C56;
            --ss-editor: #172B20;
            --ss-editor-ink: #E5EBDD;
            --ss-rule: #C9CEC1;
            --ss-tint: #E5E1D7;
            --ss-terracotta: #A8553F;
            --ss-serif: "Instrument Serif", "Iowan Old Style", "Palatino Linotype",
                        Georgia, "Times New Roman", serif;
            --ss-sans: "IBM Plex Sans", "Segoe UI", system-ui, -apple-system,
                      "Helvetica Neue", Arial, sans-serif;
            --ss-mono: "IBM Plex Mono", "Cascadia Mono", Consolas, "Courier New",
                      monospace;
          }

          html, body, .stApp,
          [data-testid="stMarkdownContainer"],
          [data-testid="stCaptionContainer"],
          [data-testid="stWidgetLabel"],
          [data-testid="stMetricLabel"] {
            font-family: var(--ss-sans);
          }
          /* Streamlit sets its theme font directly on prose and headings.
             Repeat the editorial faces at that level; Material icon ligatures
             and code keep their own fonts. */
          [data-testid="stMarkdownContainer"] :is(p, li) {
            font-family: var(--ss-sans) !important;
          }
          [data-testid="stCaptionContainer"] p {
            font-family: var(--ss-sans);
          }
          h1, h2, h3, h4, h5, h6 {
            font-family: var(--ss-serif) !important;
            font-weight: 400 !important;
            letter-spacing: -0.012em;
            color: var(--ss-ink);
          }
          [data-testid="stHeadingWithActionElements"] h2,
          [data-testid="stHeadingWithActionElements"] h3 {
            font-size: 1.85rem !important;
            line-height: 1.08 !important;
          }
          [data-testid="stHeadingWithActionElements"] h2.ss-section-title {
            font-size: 2.05rem !important;
          }
          /* Streamlit adds a hover anchor icon to markdown headings. The
             section title is already part of a numbered editorial system, so
             the extra icon is unnecessary chrome. */
          [data-testid="stHeaderActionElements"] { display: none !important; }
          [data-testid="stIconMaterial"] {
            font-family: "Material Symbols Rounded" !important;
          }

          .stApp {
            background: var(--ss-paper);
            color: var(--ss-ink);
          }
          [data-testid="stAppViewContainer"],
          [data-testid="stMain"] {
            background: var(--ss-paper);
          }
          header[data-testid="stHeader"] {
            background: transparent;
          }
          [data-testid="stAppDeployButton"],
          [data-testid="stStatusWidget"] {
            display: none;
          }
          [data-testid="stToolbar"] { right: 0.6rem; }
          [data-testid="stMainMenu"],
          [data-testid="stToolbarActions"] { display: none; }

          .block-container {
            max-width: 1600px;
            padding-top: 1.7rem;
            padding-bottom: 4rem;
            padding-left: 3rem;
            padding-right: 3rem;
          }

          /* --- Editorial masthead -------------------------------------- */
          .ss-brandbar {
            display: flex;
            align-items: baseline;
            gap: 1rem;
            margin-bottom: 1.55rem;
          }
          .ss-brand {
            font-family: var(--ss-serif);
            font-size: 1.95rem;
            font-weight: 400;
            line-height: 1;
            letter-spacing: -0.01em;
            color: var(--ss-ink);
          }
          .ss-brand span { color: var(--ss-forest); }
          .ss-brand-descriptor {
            font-family: var(--ss-mono);
            font-size: 0.58rem;
            font-weight: 500;
            letter-spacing: 0.24em;
            text-transform: uppercase;
            color: var(--ss-forest);
          }
          .ss-page-head {
            border-top: 1px solid var(--ss-ink);
            padding-top: 1.05rem;
            margin-bottom: 2rem;
          }
          .ss-page-title {
            margin: 0;
            font-family: var(--ss-serif);
            font-size: clamp(2.7rem, 5vw, 3.65rem) !important;
            font-weight: 400 !important;
            line-height: 0.98;
            letter-spacing: -0.02em;
            color: var(--ss-ink);
          }
          .ss-page-sub {
            margin: 0.7rem 0 0;
            font-family: var(--ss-sans);
            font-style: italic;
            font-size: 1rem;
            line-height: 1.5;
            color: var(--ss-muted);
          }

          /* --- Sequence editor ------------------------------------------ */
          .ss-editor-label {
            display: flex;
            align-items: baseline;
            justify-content: space-between;
            gap: 1rem;
            border-top: 1px solid var(--ss-ink);
            padding-top: 0.7rem;
            margin-bottom: 0.7rem;
          }
          .ss-editor-label span:first-child {
            font-family: var(--ss-mono);
            font-size: 0.66rem;
            font-weight: 500;
            letter-spacing: 0.17em;
            text-transform: uppercase;
            color: var(--ss-ink);
          }
          .ss-editor-note {
            font-family: var(--ss-mono);
            font-size: 0.64rem;
            letter-spacing: 0.05em;
            color: var(--ss-muted);
            white-space: nowrap;
          }
          .st-key-editor_shell {
            background: var(--ss-editor);
            border: 1px solid #2B3D31;
            padding: 1.05rem 1.1rem 1rem;
          }
          .st-key-editor_shell [data-testid="stRadioGroup"] {
            gap: 1.4rem;
            flex-wrap: wrap;
            margin-bottom: 0.7rem;
          }
          .st-key-editor_shell [data-testid="stRadioOption"] {
            padding: 0.2rem 0 0.45rem;
            background: transparent !important;
            border: 0 !important;
            border-bottom: 1px solid transparent !important;
            border-radius: 0 !important;
            color: #A9B8A9;
            font-family: var(--ss-mono);
            font-size: 0.68rem;
            letter-spacing: 0.06em;
            text-transform: uppercase;
          }
          .st-key-editor_shell [data-testid="stRadioOption"] p {
            font-family: var(--ss-mono) !important;
            font-size: 0.68rem !important;
            text-transform: uppercase;
            letter-spacing: 0.06em;
          }
          .st-key-editor_shell [data-testid="stRadioOption"]:has(input:checked) {
            color: var(--ss-paper);
            border-bottom-color: var(--ss-accent) !important;
          }
          .st-key-editor_shell
            [data-testid="stRadioOption"] > div > div:first-child {
            display: none;
          }
          .st-key-editor_shell [data-testid="stRadioOption"] > div {
            gap: 0;
          }
          .st-key-editor_shell [data-testid="stTextArea"] {
            position: relative;
          }
          /* The row numbers live inside the editor rather than in a Streamlit
             column. Columns stack on phones, which would put the whole gutter
             above the textarea; an overlay keeps the two aligned at every
             width. */
          .st-key-editor_shell [data-testid="stTextArea"]::before {
            content: "01\A 02\A 03\A 04\A 05\A 06\A 07\A 08\A 09\A 10";
            position: absolute;
            top: 12px;
            left: 16px;
            width: 32px;
            z-index: 2;
            white-space: pre;
            text-align: right;
            font-family: var(--ss-mono);
            font-size: 12px;
            line-height: 24px;
            color: #6F8372;
            pointer-events: none;
            user-select: none;
          }
          .st-key-editor_shell [data-testid="stTextArea"] label {
            display: none;
          }
          .st-key-editor_shell [data-testid="stTextArea"] > div,
          .st-key-editor_shell .stTextArea > div {
            border: 0 !important;
            background: transparent !important;
            box-shadow: none !important;
          }
          .st-key-editor_shell textarea,
          .st-key-editor_shell .stTextArea textarea {
            background: var(--ss-editor) !important;
            color: var(--ss-editor-ink) !important;
            border: 0 !important;
            border-radius: 0 !important;
            box-shadow: none !important;
            padding: 12px 14px 12px 64px !important;
            font-family: var(--ss-mono) !important;
            font-size: 14px !important;
            line-height: 24px !important;
            letter-spacing: 0.035em;
            caret-color: var(--ss-accent);
            resize: none !important;
            white-space: pre !important;
            overflow-wrap: normal !important;
            overflow-x: auto !important;
          }
          .st-key-editor_shell textarea::placeholder {
            color: #7C8D7D;
            opacity: 1;
          }
          .st-key-editor_shell textarea:focus {
            border: 0 !important;
            box-shadow: none !important;
            outline: none !important;
          }
          .st-key-editor_shell textarea::selection {
            background: rgba(163, 184, 149, 0.32);
          }
          .st-key-editor_shell [data-testid="stFileUploaderDropzone"] {
            background: var(--ss-editor) !important;
            border: 1px dashed var(--ss-accent) !important;
            border-radius: 0 !important;
            color: var(--ss-editor-ink);
            min-height: 5.2rem !important;
            padding: 0.65rem 0.8rem !important;
            display: flex;
            align-items: center;
            justify-content: space-between;
            gap: 0.55rem 1rem;
            flex-wrap: wrap;
          }
          /* Streamlit ships a Material ligature for this button. The icon font
             is not loaded here, so it renders the literal word "upload" next
             to the real Upload label. Hide the ligature and keep the control. */
          .st-key-editor_shell [data-testid="stFileUploaderDropzone"] [data-testid="stIconMaterial"],
          .st-key-editor_shell [data-testid="stFileUploaderDropzone"] span:has(> [data-testid="stIconMaterial"]) {
            display: none !important;
          }
          .st-key-editor_shell [data-testid="stFileUploaderDropzoneInstructions"] {
            margin: 0 !important;
            text-align: right;
          }
          .st-key-editor_shell [data-testid="stFileUploaderDropzoneInstructions"] * {
            color: var(--ss-accent) !important;
            font-family: var(--ss-mono) !important;
            font-size: 0.62rem !important;
            line-height: 1.5 !important;
          }
          .st-key-editor_shell [data-testid="stFileUploaderDropzone"] button {
            background: var(--ss-forest) !important;
            border: 1px solid var(--ss-forest) !important;
            border-radius: 0 !important;
            color: var(--ss-paper) !important;
            font-family: var(--ss-mono) !important;
            font-size: 0.63rem !important;
            letter-spacing: 0.1em;
            text-transform: uppercase;
            min-height: 2.1rem;
            padding: 0.3rem 0.85rem;
          }
          .st-key-editor_shell [data-testid="stFileUploaderDropzone"] button p {
            color: var(--ss-paper) !important;
            font-family: var(--ss-mono) !important;
            font-size: 0.63rem !important;
            letter-spacing: 0.1em;
          }
          .st-key-editor_shell [data-testid="stFileUploaderDropzone"] button:hover {
            background: var(--ss-accent) !important;
            border-color: var(--ss-accent) !important;
          }
          .st-key-editor_shell [data-testid="stFileUploaderDropzone"] button:hover p {
            color: var(--ss-deep) !important;
          }
          .st-key-editor_shell [data-testid="stFileUploaderDropzone"] > div:has([data-testid="stFileChips"]) {
            display: flex;
            align-items: center;
            gap: 0.5rem;
            flex-wrap: wrap;
            width: 100%;
          }
          .st-key-editor_shell [data-testid="stFileChips"] {
            display: flex !important;
            flex-direction: row !important;
            align-items: center !important;
            gap: 0.5rem !important;
            width: auto !important;
          }
          .st-key-editor_shell [data-testid="stFileChips"] > div {
            width: auto !important;
          }
          .st-key-editor_shell [data-testid="stFileChip"] {
            background: rgba(229, 235, 221, 0.05) !important;
            border: 1px solid #3A4C3E !important;
            border-radius: 0 !important;
            color: var(--ss-editor-ink) !important;
            padding: 0.25rem 0.4rem !important;
            box-shadow: none !important;
          }
          .st-key-editor_shell [data-testid="stFileChip"] * {
            font-family: var(--ss-mono) !important;
          }
          .st-key-editor_shell [data-testid="stFileChipName"] {
            color: var(--ss-editor-ink) !important;
            font-size: 0.68rem !important;
          }
          .st-key-editor_shell [data-testid="stFileChipName"] + div {
            color: var(--ss-accent) !important;
            font-size: 0.58rem !important;
          }
          .st-key-editor_shell [data-testid="stFileChip"] svg {
            color: var(--ss-accent) !important;
            fill: currentColor !important;
          }
          .st-key-editor_shell [data-testid="stFileChipDeleteBtn"] button {
            background: transparent !important;
            border: 0 !important;
            color: var(--ss-accent) !important;
            min-height: 0 !important;
            padding: 0 0.15rem !important;
          }
          /* The single-file uploader still offers an "Add files" button after
             selection. Hide its two icon-font labels and draw a plain plus. */
          .st-key-editor_shell [data-testid="stFileUploaderDropzone"] button[data-testid="stBaseButton-borderlessIcon"] {
            display: flex;
            align-items: center;
            justify-content: center;
            width: 2.1rem !important;
            min-width: 2.1rem !important;
            height: 2.1rem !important;
            min-height: 2.1rem !important;
            flex: 0 0 2.1rem !important;
            padding: 0 !important;
            background: transparent !important;
            border: 1px solid #3A4C3E !important;
            border-radius: 0 !important;
            color: var(--ss-accent) !important;
          }
          .st-key-editor_shell [data-testid="stFileUploaderDropzone"] button[data-testid="stBaseButton-borderlessIcon"] > div > span {
            display: none !important;
          }
          .st-key-editor_shell [data-testid="stFileUploaderDropzone"] button[data-testid="stBaseButton-borderlessIcon"]::before {
            content: "+";
            font-family: var(--ss-mono);
            font-size: 1.05rem;
            line-height: 1;
            color: var(--ss-accent);
          }
          .st-key-editor_shell [data-testid="stFileUploaderDropzone"] button[data-testid="stBaseButton-borderlessIcon"]:hover {
            background: rgba(163, 184, 149, 0.12) !important;
            border-color: var(--ss-accent) !important;
          }
          .st-key-editor_shell [data-testid="stWidgetLabel"] p {
            color: #A9B8A9 !important;
            font-family: var(--ss-mono) !important;
            font-size: 0.64rem !important;
            letter-spacing: 0.12em;
            text-transform: uppercase;
          }
          .st-key-editor_shell .stFormSubmitButton > button,
          .st-key-editor_shell button[kind="primaryFormSubmit"],
          .st-key-editor_shell button[data-testid="stBaseButton-primaryFormSubmit"] {
            width: 100%;
            min-height: 2.7rem;
            margin-top: 0.65rem;
            background: var(--ss-accent) !important;
            border: 1px solid var(--ss-accent) !important;
            border-radius: 0 !important;
            color: var(--ss-deep) !important;
            font-family: var(--ss-mono) !important;
            font-size: 0.7rem !important;
            font-weight: 500 !important;
            letter-spacing: 0.16em;
            text-transform: uppercase;
            box-shadow: none !important;
          }
          .st-key-editor_shell .stFormSubmitButton > button:hover,
          .st-key-editor_shell button[kind="primaryFormSubmit"]:hover {
            background: #B4C9A7 !important;
            border-color: #B4C9A7 !important;
            color: var(--ss-deep) !important;
          }
          .st-key-editor_shell [data-testid="stAlert"] {
            background: rgba(229, 235, 221, 0.06) !important;
            border: 1px solid #3A4C3E !important;
            border-left: 2px solid var(--ss-terracotta) !important;
            border-radius: 0 !important;
            margin-top: 0.7rem;
          }
          .st-key-editor_shell [data-testid="stAlert"] p,
          .st-key-editor_shell [data-testid="stAlert"] li {
            color: var(--ss-editor-ink) !important;
            font-family: var(--ss-sans) !important;
          }
          .st-key-editor_shell [data-testid="stCaptionContainer"] p {
            color: #93A596 !important;
            font-family: var(--ss-mono) !important;
            font-size: 0.65rem !important;
            line-height: 1.6;
          }

          /* --- Active record strip ------------------------------------- */
          .ss-active-strip {
            display: flex;
            align-items: baseline;
            gap: 0.85rem;
            flex-wrap: wrap;
            border-bottom: 1px solid var(--ss-rule);
            padding: 0.7rem 0 0.55rem;
          }
          .ss-strip-label {
            font-family: var(--ss-mono);
            font-size: 0.6rem;
            font-weight: 500;
            letter-spacing: 0.18em;
            text-transform: uppercase;
            color: var(--ss-forest);
          }
          .ss-strip-name {
            font-family: var(--ss-mono);
            font-size: 0.78rem;
            color: var(--ss-ink);
            overflow-wrap: anywhere;
          }
          .ss-strip-meta {
            margin-left: auto;
            font-family: var(--ss-mono);
            font-size: 0.68rem;
            color: var(--ss-muted);
            white-space: nowrap;
          }

          /* --- Analysis navigation ------------------------------------- */
          div[role="tablist"] {
            display: flex;
            gap: 1.9rem;
            background: transparent !important;
            border: 0 !important;
            border-bottom: 1px solid var(--ss-rule) !important;
            border-radius: 0 !important;
            padding: 0 !important;
            margin-top: 1.45rem;
            overflow-x: visible;
          }
          [data-testid="stTab"] {
            min-height: 0;
            padding: 0.8rem 0 !important;
            background: transparent !important;
            border-radius: 0 !important;
            box-shadow: none;
            color: var(--ss-muted);
            font-family: var(--ss-sans);
            font-size: 0.84rem;
            font-weight: 400;
            white-space: nowrap;
            transition: color 120ms ease;
          }
          [data-testid="stTab"] p {
            font-family: var(--ss-sans) !important;
            font-size: 0.84rem !important;
          }
          [data-testid="stTab"]:hover {
            background: transparent !important;
            color: var(--ss-ink);
          }
          [data-testid="stTab"][aria-selected="true"] {
            color: var(--ss-ink);
            box-shadow: inset 0 -2px 0 var(--ss-forest);
          }
          [data-testid="stTab"][aria-selected="true"] p {
            color: var(--ss-ink) !important;
          }
          .react-aria-SelectionIndicator { display: none !important; }
          [role="tabpanel"] { padding-top: 1.35rem; }
          .stTabs { margin-top: 0.15rem; }

          /* --- Section heads ------------------------------------------- */
          .ss-section-head {
            display: flex;
            align-items: baseline;
            gap: 1rem;
            border-top: 1px solid var(--ss-ink);
            padding-top: 0.7rem;
            margin-bottom: 1.15rem;
          }
          .ss-index {
            font-family: var(--ss-mono);
            font-size: 0.66rem;
            letter-spacing: 0.06em;
            color: var(--ss-forest);
          }
          .ss-validation-kicker {
            border-top: 1px solid var(--ss-ink);
            padding-top: 0.7rem;
            margin-bottom: 0.3rem;
          }
          .ss-section-title {
            margin: 0;
            font-family: var(--ss-serif);
            font-size: 2.05rem !important;
            font-weight: 400 !important;
            line-height: 1.02;
            letter-spacing: -0.015em;
            color: var(--ss-ink);
          }
          .ss-section-lede {
            margin: 0.42rem 0 0;
            max-width: 68ch;
            font-family: var(--ss-sans);
            font-size: 0.88rem;
            line-height: 1.55;
            color: var(--ss-muted);
          }

          /* --- Record panel and facts ---------------------------------- */
          .st-key-record_panel {
            border-top: 1px solid var(--ss-ink);
            border-bottom: 1px solid var(--ss-rule);
            padding: 1rem 0 0.85rem;
          }
          .ss-record-head {
            display: flex;
            align-items: flex-start;
            justify-content: space-between;
            gap: 1.4rem;
          }
          .ss-kicker {
            font-family: var(--ss-mono);
            font-size: 0.6rem;
            font-weight: 500;
            letter-spacing: 0.18em;
            text-transform: uppercase;
            color: var(--ss-forest);
          }
          .ss-record-title {
            margin: 0.32rem 0 0;
            font-family: var(--ss-serif);
            font-size: 2.05rem !important;
            font-weight: 400 !important;
            line-height: 1.05;
            overflow-wrap: anywhere;
            color: var(--ss-ink);
          }
          .ss-record-desc {
            margin: 0.3rem 0 0;
            font-family: var(--ss-sans);
            font-size: 0.82rem;
            line-height: 1.5;
            color: var(--ss-muted);
            overflow-wrap: anywhere;
          }
          .ss-record-length {
            flex: none;
            font-family: var(--ss-serif);
            font-size: 2.55rem !important;
            line-height: 0.9;
            color: var(--ss-ink);
            white-space: nowrap;
          }
          .ss-record-length small {
            margin-left: 0.25rem;
            font-family: var(--ss-mono);
            font-size: 0.6rem;
            letter-spacing: 0.1em;
            color: var(--ss-muted);
          }
          .ss-facts {
            display: grid;
            grid-template-columns: repeat(auto-fit, minmax(122px, 1fr));
            margin: 1rem 0 0.8rem;
            border-top: 1px solid var(--ss-rule);
          }
          .ss-facts--record {
            grid-template-columns: repeat(4, minmax(0, 1fr));
          }
          .ss-fact {
            min-width: 0;
            padding: 0.55rem 0.8rem 0.42rem 0;
            border-right: 1px solid var(--ss-rule);
          }
          .ss-fact:last-child { border-right: 0; }
          .ss-fact span {
            display: block;
            font-family: var(--ss-mono);
            font-size: 0.58rem;
            letter-spacing: 0.12em;
            text-transform: uppercase;
            color: var(--ss-muted);
          }
          .ss-fact strong {
            display: block;
            margin-top: 0.22rem;
            font-family: var(--ss-mono);
            font-size: 0.82rem;
            font-weight: 400;
            color: var(--ss-ink);
            overflow-wrap: anywhere;
          }
          .ss-preview {
            margin: 0.15rem 0 0.65rem;
            padding: 0.55rem 0.7rem;
            border: 1px solid var(--ss-rule);
            background: var(--ss-paper-deep);
            font-family: var(--ss-mono);
            font-size: 0.75rem;
            line-height: 1.85;
            letter-spacing: 0.07em;
            color: var(--ss-forest);
            overflow-wrap: anywhere;
          }

          /* --- Metrics -------------------------------------------------- */
          [data-testid="stMetric"] {
            background: transparent;
            border: 0;
            border-top: 1px solid var(--ss-rule);
            border-radius: 0;
            padding: 0.55rem 0 0.3rem;
          }
          [data-testid="stMetricLabel"] p {
            font-family: var(--ss-mono) !important;
            font-size: 0.6rem !important;
            font-weight: 500 !important;
            letter-spacing: 0.13em;
            text-transform: uppercase;
            color: var(--ss-muted) !important;
          }
          [data-testid="stMetricValue"] {
            font-family: var(--ss-serif);
            font-size: 1.95rem;
            font-weight: 400;
            line-height: 1.05;
            color: var(--ss-ink);
            font-variant-numeric: tabular-nums;
            white-space: normal !important;
            overflow: visible !important;
            text-overflow: clip !important;
          }
          [data-testid="stMetricValue"] div {
            font-family: var(--ss-serif) !important;
            white-space: normal !important;
            overflow: visible !important;
            text-overflow: clip !important;
          }
          [data-testid="stMetricDelta"] {
            font-family: var(--ss-mono);
            font-size: 0.7rem;
          }

          /* --- Charts and sequence blocks ------------------------------ */
          .st-key-frequency_chart,
          .st-key-gc_chart,
          .st-key-orf_chart {
            border-top: 1px solid var(--ss-ink);
            padding-top: 0.65rem;
          }
          /* The GC profile is deliberately compact; the six-frame map is the
             widest analytical surface in the application. */
          .st-key-gc_chart { max-width: 780px; }
          .st-key-orf_chart {
            border-bottom: 1px solid var(--ss-rule);
            padding-bottom: 0.35rem;
          }
          .st-key-frequency_chart [data-testid="stImage"],
          .st-key-gc_chart [data-testid="stImage"],
          .st-key-orf_chart [data-testid="stImage"] { background: transparent; }
          .ss-seq-block {
            border-top: 1px solid var(--ss-ink);
            padding-top: 0.55rem;
            margin-top: 1.35rem;
          }
          .ss-seq-block:first-of-type { margin-top: 0.2rem; }
          .ss-seq-head {
            display: flex;
            align-items: baseline;
            justify-content: space-between;
            gap: 1rem;
          }
          .ss-seq-name {
            font-family: var(--ss-mono);
            font-size: 0.62rem;
            font-weight: 500;
            letter-spacing: 0.17em;
            text-transform: uppercase;
            color: var(--ss-forest);
          }
          .ss-seq-meta {
            font-family: var(--ss-mono);
            font-size: 0.62rem;
            color: var(--ss-muted);
          }
          .ss-strand-head {
            margin: 1.3rem 0 0.35rem;
            padding-top: 0.55rem;
            border-top: 1px solid var(--ss-ink);
            font-family: var(--ss-mono);
            font-size: 0.64rem;
            font-weight: 500;
            letter-spacing: 0.15em;
            text-transform: uppercase;
            color: var(--ss-forest);
          }
          .ss-frame-head {
            margin: 0.9rem 0 0.15rem;
            font-family: var(--ss-mono);
            font-size: 0.66rem;
            letter-spacing: 0.08em;
            text-transform: uppercase;
            color: var(--ss-muted);
          }

          /* --- Widgets -------------------------------------------------- */
          .ss-scroll-note {
            display: none;
            margin: 0.45rem 0 0;
            font-family: var(--ss-mono);
            font-size: 0.6rem;
            letter-spacing: 0.04em;
            color: var(--ss-muted);
          }
          [data-testid="stWidgetLabel"] p {
            font-family: var(--ss-mono) !important;
            font-size: 0.62rem !important;
            font-weight: 500 !important;
            letter-spacing: 0.12em;
            text-transform: uppercase;
            color: var(--ss-muted) !important;
          }
          [data-testid="stRadioGroup"] {
            gap: 1.15rem;
            flex-wrap: wrap;
          }
          [data-testid="stRadioOption"] {
            background: transparent;
            border: 0;
            border-bottom: 1px solid transparent;
            border-radius: 0;
            padding: 0.15rem 0 0.35rem;
            font-family: var(--ss-sans);
            font-size: 0.8rem;
            color: var(--ss-muted);
            cursor: pointer;
          }
          [data-testid="stRadioOption"]:has(input:checked) {
            border-bottom-color: var(--ss-forest);
            color: var(--ss-ink);
          }
          [data-testid="stSlider"] [data-baseweb="slider"] div[role="slider"] {
            border-color: var(--ss-forest);
            background: var(--ss-paper);
          }
          [data-testid="stSelectbox"] [data-baseweb="select"] > div {
            background: var(--ss-paper-deep);
            border: 1px solid var(--ss-rule);
            border-radius: 0;
            font-family: var(--ss-mono);
            font-size: 0.76rem;
          }
          .stButton > button,
          .stFormSubmitButton > button,
          .stDownloadButton > button {
            border-radius: 0;
            border: 1px solid var(--ss-forest);
            background: transparent;
            color: var(--ss-forest);
            font-family: var(--ss-mono);
            font-size: 0.68rem;
            font-weight: 500;
            letter-spacing: 0.1em;
            text-transform: uppercase;
            box-shadow: none;
          }
          .stButton > button:hover,
          .stFormSubmitButton > button:hover {
            border-color: var(--ss-ink);
            background: transparent;
            color: var(--ss-ink);
          }
          button[kind="primary"],
          button[kind="primaryFormSubmit"],
          button[data-testid="stBaseButton-primary"],
          button[data-testid="stBaseButton-primaryFormSubmit"] {
            background: var(--ss-forest) !important;
            border-color: var(--ss-forest) !important;
            color: var(--ss-paper) !important;
          }
          button[kind="primary"]:hover,
          button[kind="primaryFormSubmit"]:hover,
          button[data-testid="stBaseButton-primary"]:hover,
          button[data-testid="stBaseButton-primaryFormSubmit"]:hover {
            background: var(--ss-ink) !important;
            border-color: var(--ss-ink) !important;
            color: var(--ss-paper) !important;
          }
          button[kind="primary"]:focus-visible,
          button[kind="primaryFormSubmit"]:focus-visible {
            box-shadow: 0 0 0 3px rgba(83, 108, 86, 0.22) !important;
          }

          /* --- Tables, expanders, code and alerts ----------------------- */
          [data-testid="stDataFrame"] {
            border: 1px solid var(--ss-rule);
            border-radius: 0;
          }
          [data-testid="stExpander"] {
            border: 0;
            border-top: 1px solid var(--ss-rule);
            border-radius: 0;
            background: transparent;
          }
          [data-testid="stExpander"] details {
            border: 0;
            border-radius: 0;
            background: transparent;
          }
          [data-testid="stExpander"] summary {
            padding: 0.6rem 0;
            font-family: var(--ss-sans);
            font-size: 0.84rem;
            font-weight: 400;
          }
          [data-testid="stExpander"] summary:hover {
            color: var(--ss-forest);
          }
          [data-testid="stExpander"] summary p {
            font-family: var(--ss-mono) !important;
            font-size: 0.75rem !important;
          }
          [data-testid="stCode"] pre {
            border: 1px solid var(--ss-rule) !important;
            border-radius: 0 !important;
            background: var(--ss-paper-deep) !important;
            max-height: 15rem;
          }
          [data-testid="stCode"] pre code {
            font-family: var(--ss-mono) !important;
            color: var(--ss-ink) !important;
            white-space: pre-wrap !important;
            overflow-wrap: anywhere;
          }
          [data-testid="stCode"] button {
            color: var(--ss-muted);
          }
          [data-testid="stAlert"] {
            border: 1px solid var(--ss-rule);
            border-left: 2px solid var(--ss-forest);
            border-radius: 0;
            background: var(--ss-paper-deep) !important;
          }
          [data-testid="stAlertContainer"],
          [data-testid="stAlertContentInfo"],
          [data-testid="stAlertContentSuccess"],
          [data-testid="stAlertContentWarning"],
          [data-testid="stAlertContentError"] {
            background: transparent !important;
          }
          [data-testid="stAlert"]:has([data-testid="stAlertContentSuccess"]) {
            border-left-color: var(--ss-forest) !important;
          }
          [data-testid="stAlert"]:has([data-testid="stAlertContentWarning"]) {
            border-left-color: #A9823E !important;
          }
          [data-testid="stAlert"]:has([data-testid="stAlertContentError"]) {
            border-left-color: var(--ss-terracotta) !important;
          }
          [data-testid="stAlert"] svg {
            color: var(--ss-forest) !important;
            fill: var(--ss-forest) !important;
          }
          [data-testid="stAlert"]:has([data-testid="stAlertContentError"]) svg {
            color: var(--ss-terracotta) !important;
            fill: var(--ss-terracotta) !important;
          }
          [data-testid="stAlert"] p,
          [data-testid="stAlert"] li {
            font-family: var(--ss-sans) !important;
            color: var(--ss-ink) !important;
          }
          [data-testid="stVerticalBlockBorderWrapper"] {
            background: transparent;
            border: 1px solid var(--ss-rule) !important;
            border-radius: 0;
          }
          [data-testid="stVerticalBlockBorderWrapper"] > div {
            padding: 0.9rem 1rem;
          }
          hr { border-color: var(--ss-rule) !important; }

          /* --- Responsive ---------------------------------------------- */
          @media (max-width: 1100px) {
            div[role="tablist"] {
              flex-wrap: wrap;
              gap: 0.35rem 1.45rem;
              overflow-x: visible;
            }
            [data-testid="stTab"] { flex: 0 0 auto; }
            .ss-facts--record {
              grid-template-columns: repeat(2, minmax(0, 1fr));
            }
          }
          @media (max-width: 900px) {
            .block-container {
              padding-left: 1.15rem;
              padding-right: 1.15rem;
              padding-top: 1.25rem;
            }
            .ss-page-title { font-size: 2.55rem; }
            .ss-brand { font-size: 1.7rem; }
            .ss-brandbar { margin-bottom: 1.2rem; gap: 0.65rem; }
            .ss-editor-note { display: none; }
            div[role="tablist"] { gap: 0.3rem 1.1rem; }
            [data-testid="stTab"] { padding: 0.7rem 0 !important; }
            [data-testid="stTab"] p { font-size: 0.78rem !important; }
            .ss-record-title { font-size: 1.7rem; }
            .ss-record-length { font-size: 2rem; }
            .st-key-frequency_chart,
            .st-key-gc_chart,
            .st-key-orf_chart {
              overflow-x: auto;
              max-width: 100%;
            }
            .st-key-gc_chart { max-width: 100%; }
            /* Widen the chart's own element container, not the image alone.
               A fixed-width image inside Streamlit's clipping container
               centres itself and hides part of the chart beyond reach. */
            .st-key-frequency_chart > [data-testid="stElementContainer"],
            .st-key-gc_chart > [data-testid="stElementContainer"] {
              min-width: 760px;
              overflow: visible !important;
            }
            .st-key-orf_chart > [data-testid="stElementContainer"] {
              min-width: 1080px;
              overflow: visible !important;
            }
            .st-key-frequency_chart [data-testid="stImageContainer"],
            .st-key-gc_chart [data-testid="stImageContainer"],
            .st-key-orf_chart [data-testid="stImageContainer"] {
              justify-content: flex-start !important;
            }
            .st-key-frequency_chart [data-testid="stImage"],
            .st-key-gc_chart [data-testid="stImage"],
            .st-key-orf_chart [data-testid="stImage"],
            .st-key-frequency_chart img,
            .st-key-gc_chart img,
            .st-key-orf_chart img {
              width: 100% !important;
              min-width: 0 !important;
              max-width: 100% !important;
              margin-left: 0 !important;
              margin-right: 0 !important;
            }
            .ss-scroll-note { display: block; }
            [data-testid="stMetricValue"] { font-size: 1.6rem; }
            .st-key-frequency_layout [data-testid="stHorizontalBlock"] {
              flex-wrap: wrap;
            }
            .st-key-frequency_layout [data-testid="stColumn"] {
              flex: 1 1 100% !important;
              width: 100% !important;
              min-width: 100% !important;
            }
            .st-key-orf_metrics [data-testid="stHorizontalBlock"],
            .st-key-gc_metrics [data-testid="stHorizontalBlock"],
            .st-key-validation_metrics [data-testid="stHorizontalBlock"] {
              flex-wrap: wrap;
            }
            .st-key-orf_metrics [data-testid="stColumn"],
            .st-key-gc_metrics [data-testid="stColumn"],
            .st-key-validation_metrics [data-testid="stColumn"] {
              flex: 1 1 45% !important;
              min-width: 45% !important;
            }
          }
          @media (max-width: 620px) {
            .ss-page-title { font-size: 2.15rem; }
            .ss-page-sub { font-size: 0.92rem; }
            .ss-section-title { font-size: 1.7rem; }
            .ss-record-head {
              flex-direction: column;
              gap: 0.55rem;
            }
            .ss-record-length { font-size: 1.75rem; }
            .ss-facts--record {
              grid-template-columns: repeat(2, minmax(0, 1fr));
            }
            .ss-fact:nth-child(2) { border-right: 0; }
            div[role="tablist"] { gap: 0.25rem 0.95rem; }
            [data-testid="stTab"] p { font-size: 0.74rem !important; }
            .st-key-editor_shell [data-testid="stTextArea"]::before {
              left: 12px;
              width: 24px;
              font-size: 10px;
            }
            .st-key-editor_shell textarea,
            .st-key-editor_shell .stTextArea textarea {
              padding-left: 50px !important;
            }
            .st-key-editor_shell { padding: 0.9rem 0.85rem; }
          }
        </style>
        """,
        unsafe_allow_html=True,
    )


def render_page_header() -> None:
    """Draw the full-width editorial masthead and brand bar."""
    st.markdown(
        """
        <div class="ss-brandbar">
          <div class="ss-brand">Seq<span>Sense</span></div>
          <div class="ss-brand-descriptor">DNA Analysis</div>
        </div>
        <div class="ss-page-head">
          <h1 class="ss-page-title">Sequence Analysis</h1>
          <p class="ss-page-sub">
            Analyse DNA sequences and detect open reading frames.
          </p>
        </div>
        """,
        unsafe_allow_html=True,
    )


def render_section_header(index: str, title: str, lede: str | None = None) -> None:
    """Render a numbered editorial section heading."""
    lede_html = f'<p class="ss-section-lede">{escape(lede)}</p>' if lede else ""
    st.markdown(
        f"""
        <div class="ss-section-head">
          <span class="ss-index">{escape(index)}</span>
          <div>
            <h2 class="ss-section-title">{escape(title)}</h2>
            {lede_html}
          </div>
        </div>
        """,
        unsafe_allow_html=True,
    )


def render_fact_grid(
    facts: list[tuple[str, str]], *, modifier: str = ""
) -> None:
    """Render a flat grid of label/value facts as HTML.

    Used for the active-sequence overview and each ORF record, where a row of
    small labelled facts reads better than several full-size metrics.
    """
    classes = "ss-facts" + (f" {modifier}" if modifier else "")
    cells = "".join(
        f'<div class="ss-fact"><span>{escape(label)}</span>'
        f"<strong>{escape(value)}</strong></div>"
        for label, value in facts
    )
    st.markdown(f'<div class="{classes}">{cells}</div>', unsafe_allow_html=True)


def render_chart_scroll_note() -> None:
    """Tell narrow-screen readers that a chart can be scrolled.

    The note is hidden above 900 px, where every chart fits without scrolling.
    Charts keep a minimum readable width on phones rather than shrinking their
    labels into illegibility.
    """
    st.markdown(
        '<p class="ss-scroll-note">'
        "Scroll horizontally to inspect the full chart."
        "</p>",
        unsafe_allow_html=True,
    )


def render_sequence_preview(sequence: str) -> None:
    """Show the first part of a sequence as grouped, monospace text.

    The full sequence stays available in the code block below the preview. The
    preview groups bases in tens, which makes start/stop codons and reading
    frames easier to scan without changing the sequence itself.
    """
    preview_length = 180
    snippet = sequence[:preview_length]
    grouped = " ".join(
        snippet[index : index + 10] for index in range(0, len(snippet), 10)
    )
    suffix = " …" if len(sequence) > preview_length else ""
    st.markdown(
        f'<div class="ss-preview">{escape(grouped)}{suffix}</div>',
        unsafe_allow_html=True,
    )


def render_active_sequence(
    sequence: DNASequence,
    *,
    is_example: bool,
    record_count: int,
) -> None:
    """Show which sequence every analysis is currently using."""
    source = (
        "Bundled example"
        if is_example
        else SOURCE_LABELS.get(sequence.source_format, sequence.source_format)
    )

    if not is_example:
        st.metric("Selected sequence length", f"{sequence.length} nt")

    with st.container(key="record_panel"):
        st.markdown(
            '<div class="ss-record-head">'
            "<div>"
            '<div class="ss-kicker">Active sequence</div>'
            f'<div class="ss-record-title">{escape(sequence.identifier)}</div>'
            f'<div class="ss-record-desc">{escape(sequence.description)}</div>'
            "</div>"
            f'<div class="ss-record-length">{sequence.length}'
            "<small>nt</small></div>"
            "</div>",
            unsafe_allow_html=True,
        )
        render_fact_grid(
            [
                ("Length", f"{sequence.length} nt"),
                ("Source", source),
                ("Format", sequence.source_format.upper()),
                ("Records", str(record_count)),
            ],
            modifier="ss-facts--record",
        )
        render_sequence_preview(sequence.sequence)
        st.code(sequence.sequence, language=None)

    if is_example:
        st.caption(
            "No custom sequence submitted yet — the analyses use the bundled "
            "example record."
        )
    else:
        st.caption(
            f"**{sequence.identifier}** — {sequence.description} "
            f"({sequence.source_format.upper()} input). Every analysis tab "
            "uses this sequence."
        )


def render_editor() -> None:
    """Draw the dark sequence editor, input controls and analysis action.

    The editor is deliberately outside the tabs so it remains the anchor of the
    workspace. The form still submits paste, FASTA and TXT input through the
    same validated loading functions as before.
    """
    st.markdown(
        '<div class="ss-editor-label">'
        "<span>Sequence editor</span>"
        '<span class="ss-editor-note">Direct paste · FASTA · TXT</span>'
        "</div>",
        unsafe_allow_html=True,
    )

    with st.container(key="editor_shell"):
        if "input_method" not in st.session_state:
            st.session_state.input_method = INPUT_PASTE

        input_method = st.radio(
            "Input method",
            (INPUT_PASTE, INPUT_FASTA, INPUT_TXT),
            horizontal=True,
            key="input_method",
            label_visibility="collapsed",
        )

        # A form makes the submit button read the current editor or upload,
        # even if the browser has not committed the field on its own yet. The
        # radio stays outside so switching input methods redraws the matching
        # control immediately.
        with st.form("sequence_input", border=False):
            if input_method == INPUT_PASTE:
                pasted_text = st.text_area(
                    "Paste a DNA sequence",
                    placeholder="ATGGCTTAA",
                    height=264,
                    label_visibility="collapsed",
                )
                uploaded_file = None
            elif input_method == INPUT_FASTA:
                pasted_text = ""
                uploaded_file = st.file_uploader(
                    "Choose a FASTA file",
                    type=["fasta", "fa", "fna"],
                    label_visibility="collapsed",
                )
            else:
                pasted_text = ""
                uploaded_file = st.file_uploader(
                    "Choose a TXT file",
                    type=["txt"],
                    label_visibility="collapsed",
                )

            submitted = st.form_submit_button(
                "Analyse Sequence", type="primary", width="stretch"
            )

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
                # On failure the previous selection stays active, so a bad
                # edit never wipes the analyses the reader was looking at.
                st.error(f"Could not analyse the sequence: {error}")
            else:
                st.session_state.custom_records = list(records)
                # A new file may use different identifiers, so reset the
                # record selector instead of leaving a stale choice behind.
                st.session_state.pop("record_choice", None)
                st.success(
                    f"Loaded {len(records)} sequence"
                    f"{'s' if len(records) != 1 else ''}."
                )

        st.caption(
            "Validation runs before analysis. Supported: A, C, G, T and the "
            "IUPAC codes N, R, Y, K, M, S, W, B, D, H, V."
        )


def resolve_active_sequence(
    records: list[DNASequence],
) -> tuple[DNASequence | None, bool, Exception | None]:
    """Return the record every analysis should use and whether it is the demo.

    Multi-record FASTA files keep the last chosen record in session state; the
    selector itself is drawn directly above this helper. If no custom record
    exists, the bundled example is loaded and a failure is returned instead of
    raising, so the page can show a clear error.
    """
    if records:
        if len(records) > 1:
            labels = [
                f"Record {position}: {record.identifier} ({record.length} nt)"
                for position, record in enumerate(records, start=1)
            ]
            chosen = st.session_state.get("record_choice")
            if chosen not in labels:
                chosen = labels[0]
            return records[labels.index(chosen)], False, None
        return records[0], False, None

    try:
        return load_sequence_from_path(EXAMPLE_SEQUENCE_PATH), True, None
    except (SequenceLoadingError, SequenceValidationError) as error:
        return None, True, error


# st.set_page_config must be the first Streamlit command in the script.
st.set_page_config(
    page_title="SeqSense — DNA sequence analysis",
    page_icon="🧬",
    layout="wide",
)

inject_styles()
render_page_header()
render_editor()

# --- Resolve the active sequence after this run's submission ----------------
if "custom_records" not in st.session_state:
    st.session_state.custom_records = []

custom_records: list[DNASequence] = list(st.session_state.custom_records)

if len(custom_records) > 1:
    record_labels = [
        f"Record {position}: {record.identifier} ({record.length} nt)"
        for position, record in enumerate(custom_records, start=1)
    ]
    st.selectbox(
        "Sequence record",
        record_labels,
        key="record_choice",
        help="This file contains several records. Choose the one to analyse.",
    )

active_sequence, is_example, example_error = resolve_active_sequence(custom_records)

if active_sequence is not None:
    strip_source = (
        "Bundled example"
        if is_example
        else SOURCE_LABELS.get(
            active_sequence.source_format, active_sequence.source_format
        )
    )
    st.markdown(
        '<div class="ss-active-strip">'
        '<span class="ss-strip-label">Active</span>'
        f'<span class="ss-strip-name">{escape(active_sequence.identifier)}</span>'
        f'<span class="ss-strip-meta">{active_sequence.length} nt · '
        f"{escape(strip_source)}</span>"
        "</div>",
        unsafe_allow_html=True,
    )
else:
    st.markdown(
        '<div class="ss-active-strip">'
        '<span class="ss-strip-label">Active</span>'
        '<span class="ss-strip-name">Unavailable</span>'
        '<span class="ss-strip-meta">The bundled example could not be loaded'
        "</span></div>",
        unsafe_allow_html=True,
    )

chart_theme = active_chart_theme()

# --- Analysis navigation ----------------------------------------------------
(
    overview_tab,
    frequency_tab,
    gc_tab,
    strand_tab,
    orf_tab,
    validation_tab,
    export_tab,
) = st.tabs(TAB_LABELS)

with overview_tab:
    render_section_header(
        "01",
        "Overview",
        "The record every analysis below is currently using.",
    )

    if active_sequence is None:
        st.error(f"Could not analyse {EXAMPLE_SEQUENCE_PATH}: {example_error}")
    else:
        render_active_sequence(
            active_sequence,
            is_example=is_example,
            record_count=len(custom_records) if custom_records else 1,
        )

with frequency_tab:
    render_section_header(
        "02",
        "Nucleotide Frequency",
        "Base composition of the active record, with canonical and ambiguous "
        "counts kept separate.",
    )

    if active_sequence is None:
        st.error(f"Could not analyse {EXAMPLE_SEQUENCE_PATH}: {example_error}")
    else:
        active_frequency = analyse_nucleotide_frequency(active_sequence.sequence)
        with st.container(key="frequency_layout"):
            table_column, chart_column = st.columns([1, 1.55], gap="large")

        with table_column:
            st.metric("Sequence length", f"{active_frequency.length} nt")
            st.dataframe(
                active_frequency.to_dataframe(),
                hide_index=True,
                column_config={
                    "Percentage (%)": st.column_config.NumberColumn(
                        "Percentage (%)", format="%.2f"
                    ),
                    "Type": st.column_config.TextColumn("Type"),
                },
            )
            st.caption(
                "Percentages are shares of the full sequence length. "
                "Ambiguous IUPAC codes are counted on their own."
            )

        with chart_column:
            with st.container(key="frequency_chart"):
                st.pyplot(
                    build_frequency_bar_chart(
                        active_frequency,
                        title=f"{active_sequence.identifier} — nucleotide frequency",
                        theme=chart_theme,
                        figsize=(7.0, 3.7),
                    )
                )
            render_chart_scroll_note()
            st.caption(
                "Zero-count canonical bases stay on the chart so an absent "
                "base is visible rather than missing."
            )

with gc_tab:
    render_section_header(
        "03",
        "GC Content",
        "Overall guanine–cytosine share and a sliding-window profile across "
        "the sequence.",
    )

    if active_sequence is None:
        st.error(f"Could not analyse {EXAMPLE_SEQUENCE_PATH}: {example_error}")
    else:
        active_frequency = analyse_nucleotide_frequency(active_sequence.sequence)

        with st.container(key="gc_settings"):
            window_control, step_control = st.columns(2, gap="large")
            window_size = window_control.slider(
                "Window size (nt)",
                min_value=1,
                max_value=active_frequency.length,
                value=min(20, active_frequency.length),
                help="Number of nucleotides measured in each window.",
            )
            if window_size == 1:
                # A one-nucleotide window can only advance one base at a
                # time. Streamlit rejects a slider whose min and max are
                # equal, so state the fixed value instead of drawing it.
                step_size = 1
                step_control.caption(
                    "Step size: **1 nt** (fixed for a 1-nt window)"
                )
            else:
                step_size = step_control.slider(
                    "Step size (nt)",
                    min_value=1,
                    max_value=window_size,
                    value=min(10, window_size),
                    help=(
                        "Nucleotides between consecutive window starts. A "
                        "step smaller than the window makes the windows "
                        "overlap."
                    ),
                )

        active_gc = analyse_gc_content(
            active_sequence.sequence,
            window_size=window_size,
            step_size=step_size,
        )

        with st.container(key="gc_metrics"):
            gc_metric, count_metric, window_metric = st.columns(3)
            gc_metric.metric(
                "Overall GC content",
                (
                    "undefined"
                    if active_gc.gc_percentage is None
                    else f"{active_gc.gc_percentage:.2f} %"
                ),
                help=(
                    "G + C divided by A + T + G + C. Ambiguous IUPAC codes "
                    "are left out of the denominator."
                ),
            )
            count_metric.metric(
                "G + C bases",
                f"{active_gc.gc_count} of {active_gc.canonical_count} nt",
            )
            window_metric.metric(
                "Windows analysed", str(len(active_gc.windows))
            )

        with st.container(key="gc_chart"):
            st.pyplot(
                build_gc_profile_chart(
                    active_gc,
                    title=(
                        f"{active_sequence.identifier} — GC content "
                        f"(window {window_size} nt, step {step_size} nt)"
                    ),
                    theme=chart_theme,
                    figsize=(8.6, 3.1),
                )
            )
        render_chart_scroll_note()

        if active_gc.undefined_windows:
            st.warning(
                f"{len(active_gc.undefined_windows)} window(s) contain no "
                "canonical bases. Their GC content is undefined, so they "
                "appear as gaps in the chart rather than as 0 %."
            )

        st.caption(
            "GC content uses A + T + G + C as its denominator, so ambiguous "
            "codes never count towards it. Window positions are 0-based "
            "starts with an exclusive end, and only full-length windows are "
            "reported."
        )

        with st.expander("Window values"):
            st.dataframe(
                active_gc.to_dataframe(),
                hide_index=True,
                column_config={
                    "GC (%)": st.column_config.NumberColumn(
                        "GC (%)", format="%.2f"
                    )
                },
            )

with strand_tab:
    render_section_header(
        "04",
        "Reverse Complement",
        "The partner strand in the same order, then read 5′ to 3′ the other "
        "way.",
    )

    if active_sequence is None:
        st.error(f"Could not analyse {EXAMPLE_SEQUENCE_PATH}: {example_error}")
    else:
        active_transformation = transform_sequence(active_sequence.sequence)
        for label, value, meta in (
            ("Original", active_transformation.original, "5′ → 3′"),
            ("Complement", active_transformation.complement, "A↔T · G↔C"),
            (
                "Reverse complement",
                active_transformation.reverse_complement,
                "partner strand · 5′ → 3′",
            ),
        ):
            st.markdown(
                '<div class="ss-seq-block">'
                '<div class="ss-seq-head">'
                f'<span class="ss-seq-name">{escape(label)}</span>'
                f'<span class="ss-seq-meta">{escape(meta)} · '
                f"{len(value)} nt</span>"
                "</div></div>",
                unsafe_allow_html=True,
            )
            st.code(value, language=None)

        st.caption(
            "Lowercase input is uppercased. IUPAC ambiguity codes are "
            "complemented too (R↔Y, K↔M, B↔V, D↔H; S, W and N pair with "
            "themselves) rather than being resolved into a specific base."
        )

with orf_tab:
    render_section_header(
        "05",
        "ORF Detection",
        "Every complete ATG-to-stop reading frame on both strands, placed on "
        "its real coordinates.",
    )

    with st.expander("How SeqSense detects and reports ORFs"):
        st.markdown(
            """
- **Complete ORFs only.** A start codon with no downstream in-frame stop codon is *incomplete*: it is counted, but never reported as an ORF.
- **Every ATG is considered.** An ORF nested inside another ORF is reported separately, and a new ATG after a stop codon starts another ORF in the same frame.
- **Standard genetic code (NCBI table 1).** Translation is done by Biopython. The start methionine is included and the terminal stop codon is removed, so protein length is `nucleotide length / 3 - 1`.
- **Coordinates.** The page shows one-based inclusive positions, as biologists write them. Reverse-strand coordinates refer to the original input sequence, not to the reverse complement. Internally SeqSense uses zero-based half-open intervals and converts reverse coordinates once, in the analysis module.
- **Ambiguous bases.** IUPAC codes are preserved and never resolved. A codon must be exactly `ATG` to start, or exactly `TAA`/`TAG`/`TGA` to stop; something like `NTG` or `TAR` is not a definite start or stop. Biopython gives a single amino acid only when every possible expansion agrees, otherwise `X`.
"""
        )

    if active_sequence is None:
        st.error(f"Could not analyse {EXAMPLE_SEQUENCE_PATH}: {example_error}")
    else:
        active_orfs = detect_orfs(active_sequence.sequence)

        with st.container(key="orf_metrics"):
            orf_count, forward_count, reverse_count, longest_count = st.columns(4)
            orf_count.metric("ORFs found", str(active_orfs.count))
            forward_count.metric(
                "Forward strand", str(len(active_orfs.forward_orfs))
            )
            reverse_count.metric(
                "Reverse strand", str(len(active_orfs.reverse_orfs))
            )
            longest_orf = active_orfs.longest_orf
            longest_count.metric(
                "Longest ORF",
                "none" if longest_orf is None else f"{longest_orf.length} nt",
                help="Nucleotide length including the stop codon.",
            )

        # The map accepts an analysis with no ORFs on purpose: six empty
        # tracks show that every frame was searched.
        with st.container(key="orf_chart"):
            st.pyplot(
                build_orf_map_chart(
                    active_orfs,
                    title=f"{active_sequence.identifier} — six-frame ORF map",
                    theme=chart_theme,
                    figsize=(12.6, 5.9),
                )
            )
        render_chart_scroll_note()

        if not active_orfs.has_orfs:
            st.info(
                "No complete open reading frames were found in the six "
                "reading frames. Every ORF needs an ATG followed by an "
                "in-frame TAA, TAG or TGA."
            )
            if active_orfs.incomplete_start_count:
                st.caption(
                    f"{active_orfs.incomplete_start_count} start codon(s) had "
                    "no downstream in-frame stop codon. Those are incomplete "
                    "ORFs, so they are not reported here."
                )
        else:
            if any(orf.has_ambiguous_bases for orf in active_orfs.orfs):
                st.caption(
                    "One or more ORFs contain ambiguous bases. Their codons "
                    "are translated as X unless every possible expansion "
                    "codes for the same amino acid."
                )

            for strand_title, strand_frames in (
                ("Forward strand (5' → 3')", active_orfs.forward_frames),
                ("Reverse strand (5' → 3')", active_orfs.reverse_frames),
            ):
                strand_orf_count = sum(
                    len(reading_frame.orfs) for reading_frame in strand_frames
                )
                st.markdown(
                    f'<div class="ss-strand-head">{escape(strand_title)}</div>',
                    unsafe_allow_html=True,
                )
                if strand_orf_count == 0:
                    st.caption("No complete ORFs on this strand.")
                    continue

                for reading_frame in strand_frames:
                    if not reading_frame.orfs:
                        continue
                    st.markdown(
                        f'<div class="ss-frame-head">Frame '
                        f"{escape(reading_frame.signed_frame)} · "
                        f"{len(reading_frame.orfs)} complete "
                        f"ORF{'s' if len(reading_frame.orfs) != 1 else ''}"
                        "</div>",
                        unsafe_allow_html=True,
                    )
                    for orf in reading_frame.orfs:
                        # The identifier, coordinates, lengths and protein
                        # stay in the label so the collapsed list is scannable.
                        with st.expander(
                            f"{orf.identifier} — {orf.coordinates_text} · "
                            f"{orf.length} nt · {orf.protein_length} aa"
                        ):
                            render_fact_grid(
                                [
                                    (
                                        "Strand",
                                        "Forward (+)"
                                        if orf.strand == "+"
                                        else "Reverse (−)",
                                    ),
                                    ("Reading frame", orf.signed_frame),
                                    ("Start (1-based)", str(orf.start_1based)),
                                    ("Stop (1-based)", str(orf.stop_1based)),
                                    ("DNA length", f"{orf.length} nt"),
                                    (
                                        "Protein length",
                                        f"{orf.protein_length} aa",
                                    ),
                                ]
                            )
                            dna_column, protein_column = st.columns(
                                2, gap="large"
                            )
                            with dna_column:
                                st.markdown("**DNA (5' → 3')**")
                                st.code(orf.dna_sequence, language=None)
                                st.caption(
                                    f"{orf.length} nt including the stop codon."
                                )
                            with protein_column:
                                st.markdown("**Protein**")
                                st.code(orf.protein_sequence, language=None)
                                st.caption(
                                    f"{orf.protein_length} aa; start methionine "
                                    "included, terminal stop removed."
                                )
                            st.caption(
                                "Coordinates are one-based and inclusive on "
                                "the input forward sequence. Internal "
                                f"half-open interval: {orf.start}–{orf.stop}."
                            )
                            if orf.has_ambiguous_bases:
                                st.caption(
                                    f"{orf.ambiguous_codon_count} codon(s) "
                                    "contain ambiguous bases, shown as X when "
                                    "the possible expansions disagree."
                                )

            with st.expander("All ORFs as a table"):
                # The analysis frame is the source of truth; the DNA column is
                # added here for display only, in the same ORF order.
                summary_table = active_orfs.to_dataframe()
                summary_table.insert(
                    6, "DNA", [orf.dna_sequence for orf in active_orfs.orfs]
                )
                st.dataframe(
                    summary_table,
                    hide_index=True,
                    column_config={
                        "DNA": st.column_config.TextColumn(
                            "DNA", width="medium"
                        ),
                        "Protein": st.column_config.TextColumn(
                            "Protein", width="medium"
                        ),
                    },
                )

        st.caption(
            "Only complete ATG-to-stop ORFs are reported. Coordinates are "
            "one-based and inclusive and always refer to the input forward "
            "sequence, including for reverse-strand ORFs; internally the "
            "analysis uses zero-based half-open intervals."
        )

with validation_tab:
    # These tests are deliberately separate from the active-sequence analysis:
    # they run on their own fixed sequences, so they never change what the
    # other tabs show and they still work if the example file is unavailable.
    st.markdown(
        '<div class="ss-validation-kicker">'
        '<span class="ss-index">06</span></div>',
        unsafe_allow_html=True,
    )
    st.subheader("ORF Testing & Validation")
    st.caption(
        "Twelve fixed, independently verified cases, compared field by field "
        "with the detector's actual output."
    )
    st.caption(
        "These fixed test sequences do not read or change the active "
        "sequence. Reverse-strand coordinates are checked on the original "
        "input sequence, not on the reverse complement."
    )

    if "orf_testing_report" not in st.session_state:
        st.session_state.orf_testing_report = None

    if st.button("Run all ORF tests", type="primary"):
        st.session_state.orf_testing_report = run_orf_test_cases()

    orf_test_report = st.session_state.orf_testing_report

    if orf_test_report is None:
        st.info(
            "Click **Run all ORF tests** to execute the twelve predefined "
            "cases. Each case shows its input, expected ORFs, actual ORFs and "
            "the field-by-field comparison behind its PASS or FAIL."
        )
    else:
        with st.container(key="validation_metrics"):
            total_tests, passed_tests, failed_tests, pass_rate = st.columns(4)
            total_tests.metric("Total tests", str(orf_test_report.total))
            passed_tests.metric("Passed tests", str(orf_test_report.passed))
            failed_tests.metric("Failed tests", str(orf_test_report.failed))
            pass_rate.metric(
                "Overall pass rate", f"{orf_test_report.pass_percentage:.1f} %"
            )

        if orf_test_report.all_passed:
            st.success(
                f"All {orf_test_report.total} predefined ORF tests passed. "
                "Every compared field matched its independently verified "
                "expected value."
            )
        else:
            st.error(
                f"{orf_test_report.failed} of {orf_test_report.total} "
                "predefined ORF tests failed. Open a failed case below to see "
                "the first differences."
            )

        st.dataframe(orf_test_report.to_dataframe(), hide_index=True)

        st.markdown(
            '<div class="ss-frame-head">Case details</div>',
            unsafe_allow_html=True,
        )
        st.caption(
            "Each case is collapsed by default. Open one to inspect its input, "
            "expected and actual ORFs, and the automatic comparison."
        )

        for position, test_result in enumerate(orf_test_report.results, start=1):
            status_icon = "✅" if test_result.passed else "❌"
            with st.expander(
                f"{status_icon} {test_result.status} — {position}. "
                f"{test_result.test_case.name}"
            ):
                if test_result.error:
                    st.error(f"The analysis raised an error: {test_result.error}")
                else:
                    st.success(
                        f"✅ PASS — all {len(test_result.comparisons)} compared "
                        "values match."
                        if test_result.passed
                        else "❌ FAIL — at least one compared value does not match."
                    )
                st.write(test_result.test_case.description)
                st.markdown("**Input sequence**")
                st.code(test_result.test_case.sequence, language=None)

                # Full-width tables keep every compared column visible. Side
                # by side, the protein and length columns are clipped on
                # narrower screens, which would hide exactly what the panel
                # is checking.
                st.markdown("**Expected results**")
                if test_result.expected_count:
                    st.dataframe(
                        test_result.expected_dataframe, hide_index=True
                    )
                else:
                    st.caption("No complete ORFs expected.")
                st.caption(
                    "Expected incomplete start codons: "
                    f"{test_result.test_case.expected_incomplete_start_count}"
                )

                st.markdown("**Actual results**")
                st.caption(
                    "Identifiers are the ones SeqSense assigned, such as "
                    "`ORF+1.1` or `ORF-2.1`; the expected table is numbered "
                    "by result order."
                )
                if test_result.actual_count:
                    st.dataframe(test_result.actual_dataframe, hide_index=True)
                else:
                    st.caption("No complete ORFs found.")
                st.caption(
                    "Actual incomplete start codons: "
                    f"{test_result.actual_analysis.incomplete_start_count}"
                    if test_result.actual_analysis is not None
                    else "Actual incomplete start codons: not available"
                )

                st.markdown("**Automatic comparison**")
                st.dataframe(
                    test_result.comparison_dataframe, hide_index=True
                )

with export_tab:
    render_section_header(
        "07",
        "Export & Reports",
        "Take the active record's results away as data, or as a complete "
        "scientific report.",
    )

    if active_sequence is None:
        st.error(
            "Exports need an analysed sequence. "
            f"Could not analyse {EXAMPLE_SEQUENCE_PATH}: {example_error}"
        )
    else:
        file_stem = safe_filename_stem(active_sequence.identifier)

        # --- CSV -----------------------------------------------------------
        st.markdown(
            '<div class="ss-frame-head">CSV exports</div>',
            unsafe_allow_html=True,
        )
        st.caption(
            "UTF-8 tables of the calculated values. Percentages are exported at "
            "full precision rather than as the rounded screen values."
        )

        csv_columns = st.columns(3, gap="large")
        with csv_columns[0]:
            st.download_button(
                "Nucleotide frequency",
                data=nucleotide_frequency_csv(active_frequency),
                file_name=f"{file_stem}_nucleotide_frequency.csv",
                mime="text/csv",
                key="export_frequency_csv",
                width="stretch",
            )
            st.caption(
                "Each base with its count, percentage and the total sequence "
                "length."
            )
        with csv_columns[1]:
            st.download_button(
                "GC content",
                data=gc_content_csv(active_gc),
                file_name=f"{file_stem}_gc_content.csv",
                mime="text/csv",
                key="export_gc_csv",
                width="stretch",
            )
            st.caption(
                f"Overall GC plus every window at the current {active_gc.window_size} "
                f"nt window / {active_gc.step_size} nt step."
            )
        with csv_columns[2]:
            if active_orfs.has_orfs:
                st.download_button(
                    "ORF results",
                    data=orf_results_csv(active_orfs),
                    file_name=f"{file_stem}_orfs.csv",
                    mime="text/csv",
                    key="export_orf_csv",
                    width="stretch",
                )
                st.caption(
                    "Coordinates, lengths, DNA and protein sequences for every "
                    "complete ORF."
                )
            else:
                st.caption(
                    "No complete ORFs were detected, so there is no ORF table "
                    "to download."
                )

        # --- FASTA ---------------------------------------------------------
        st.markdown(
            '<div class="ss-frame-head">FASTA exports</div>',
            unsafe_allow_html=True,
        )
        st.caption(
            "Wrapped FASTA records written by Biopython. Protein records add a "
            "protein suffix to the identifier and say \"protein translation\" in "
            "the description, so they cannot be mistaken for nucleotides."
        )

        sequence_columns = st.columns(3, gap="large")
        with sequence_columns[0]:
            st.download_button(
                "Original DNA",
                data=fasta_original_sequence(active_sequence),
                file_name=f"{file_stem}_original.fasta",
                mime="text/plain",
                key="export_original_fasta",
                width="stretch",
            )
            st.caption("The active sequence exactly as analysed.")
        with sequence_columns[1]:
            st.download_button(
                "Complement",
                data=fasta_complement(active_sequence, active_transformation),
                file_name=f"{file_stem}_complement.fasta",
                mime="text/plain",
                key="export_complement_fasta",
                width="stretch",
            )
            st.caption("The partner bases in the same order, not reversed.")
        with sequence_columns[2]:
            st.download_button(
                "Reverse complement",
                data=fasta_reverse_complement(
                    active_sequence, active_transformation
                ),
                file_name=f"{file_stem}_reverse_complement.fasta",
                mime="text/plain",
                key="export_reverse_fasta",
                width="stretch",
            )
            st.caption("The partner strand read 5′ → 3′.")

        if active_orfs.has_orfs:
            orf_file_columns = st.columns(2, gap="large")
            with orf_file_columns[0]:
                st.download_button(
                    "ORF nucleotides",
                    data=fasta_orf_nucleotides(active_sequence, active_orfs),
                    file_name=f"{file_stem}_orfs.fasta",
                    mime="text/plain",
                    key="export_orf_fasta",
                    width="stretch",
                )
                st.caption(
                    f"All {active_orfs.count} complete ORFs as nucleotide "
                    "records, with frame and coordinates in each description."
                )
            with orf_file_columns[1]:
                st.download_button(
                    "ORF proteins",
                    data=fasta_orf_proteins(active_sequence, active_orfs),
                    file_name=f"{file_stem}_orf_proteins.fasta",
                    mime="text/plain",
                    key="export_protein_fasta",
                    width="stretch",
                )
                st.caption(
                    "The same ORFs translated, start methionine included and "
                    "terminal stop removed."
                )
        else:
            st.info(
                "No complete open reading frames were detected, so ORF "
                "nucleotide and protein FASTA files are not offered. An empty "
                "file would look like a failed export rather than a real result."
            )

        # --- PDF -----------------------------------------------------------
        st.markdown(
            '<div class="ss-frame-head">Complete PDF report</div>',
            unsafe_allow_html=True,
        )
        st.caption(
            "A4 scientific report: sequence information, nucleotide and GC "
            "analysis with their charts, reverse complement, every ORF with "
            "protein translations, the six-frame map, page numbers and the "
            "SeqSense version."
        )

        pdf_signature = (
            active_sequence.identifier,
            active_sequence.description,
            active_sequence.sequence,
            active_sequence.source_format,
            is_example,
            active_gc.window_size,
            active_gc.step_size,
        )
        if "pdf_report" not in st.session_state:
            st.session_state.pdf_report = None
            st.session_state.pdf_report_signature = None

        pdf_action, pdf_note = st.columns([1, 1.75], gap="large")
        with pdf_action:
            prepare_pdf = st.button(
                "Prepare PDF report",
                key="prepare_pdf_report",
                width="stretch",
            )
            if prepare_pdf:
                with st.spinner("Building the PDF report…"):
                    st.session_state.pdf_report = build_pdf_report(
                        active_sequence,
                        active_frequency,
                        active_gc,
                        active_orfs,
                        active_transformation,
                        source_label=(
                            "Bundled example"
                            if is_example
                            else SOURCE_LABELS.get(
                                active_sequence.source_format,
                                active_sequence.source_format,
                            )
                        ),
                    )
                    st.session_state.pdf_report_signature = pdf_signature

        with pdf_note:
            if (
                st.session_state.pdf_report is not None
                and st.session_state.pdf_report_signature == pdf_signature
            ):
                st.download_button(
                    "Download PDF report",
                    data=st.session_state.pdf_report,
                    file_name=f"{file_stem}_seqsense_report.pdf",
                    mime="application/pdf",
                    key="export_pdf_report",
                    type="primary",
                    width="stretch",
                )
                st.caption(
                    "Built from the results currently on screen. Change the "
                    "sequence or the GC window settings and prepare it again."
                )
            else:
                st.caption(
                    "The report is generated on request because it embeds the "
                    "three charts. Prepare it once, then download as often as "
                    "needed."
                )
