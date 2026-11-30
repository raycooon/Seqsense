"""Integration tests for ORF detection in the Streamlit page.

These tests run the real ``app.py`` and check that ORF results follow the
currently selected sequence — pasted, uploaded as FASTA, uploaded as TXT, or
chosen from a multi-record FASTA file — alongside the existing analyses.

The biology is covered by ``tests/test_orf_analysis.py``; here the question is
whether the interface passes the right sequence to ``detect_orfs`` and displays
the returned coordinates and sequences without altering them.
"""

from pathlib import Path

from streamlit.testing.v1 import AppTest

APP_PATH = Path(__file__).resolve().parents[1] / "app.py"

PASTE = "Paste sequence"
FASTA_MODE = "Upload FASTA (.fasta, .fa, .fna)"
TXT_MODE = "Upload TXT (.txt)"

# AAA | ATG AAA TAA | CCC -> ORF+1.1 at one-based positions 4..12.
ORF_SEQUENCE = "AAAATGAAATAACCC"
# No ATG, so no ORF in any frame.
NO_ORF_SEQUENCE = "AAACCCGGG"
# Reverse complement of ATGAAATAA sits at input positions 5..13.
REVERSE_ORF_SEQUENCE = "CGCGTTATTTCATATATAT"
# Two ORFs in frame +1: MK at 1..9 and MP at 13..21.
TWO_ORF_SEQUENCE = "ATGAAATAAGGGATGCCCTAG"

MULTI_RECORD_FASTA = (
    b">no_orf first record\n"
    b"AAACCCGGG\n"
    b">with_orf second record\n"
    b"AAAATGAAATAACCC\n"
)


def start_app() -> AppTest:
    """Run the page in its default state."""
    app = AppTest.from_file(APP_PATH, default_timeout=120)
    app.run()
    assert not app.exception
    return app


def analyse(app: AppTest) -> AppTest:
    """Click the Analyse Sequence button and return the rerun page."""
    button = next(
        element for element in app.button if element.label == "Analyse Sequence"
    )
    button.click()
    app.run()
    return app


def metric_value(app: AppTest, label: str) -> str:
    """Return the value of the metric with ``label``."""
    return next(element.value for element in app.metric if element.label == label)


def displayed_codes(app: AppTest) -> list[str]:
    """Every code block currently on the page."""
    return [element.value for element in app.code]


def expander_labels(app: AppTest) -> list[str]:
    """Every expander label currently on the page."""
    return [element.label for element in app.expander]


def orf_table(app: AppTest):
    """Return the ORF summary table, found by its columns."""
    return next(
        element.value
        for element in app.dataframe
        if "ORF" in element.value.columns
    )


def test_bundled_example_still_shows_the_orf_section() -> None:
    app = start_app()

    assert metric_value(app, "ORFs found").isdigit()
    assert "How SeqSense detects and reports ORFs" in expander_labels(app)
    assert metric_value(app, "Sequence length") == "114 nt"


def test_pasted_sequence_drives_orf_detection() -> None:
    app = start_app()
    # Form widgets are submitted in one step, exactly as a click does.
    app.text_area[0].set_value(ORF_SEQUENCE)
    analyse(app)

    assert not app.exception
    assert metric_value(app, "ORFs found") == "1"
    assert metric_value(app, "Forward strand") == "1"
    assert metric_value(app, "Reverse strand") == "0"
    assert metric_value(app, "Longest ORF") == "9 nt"

    labels = expander_labels(app)
    assert "ORF+1.1 — 4..12 · 9 nt · 2 aa" in labels

    codes = displayed_codes(app)
    assert "ATGAAATAA" in codes
    assert "MK" in codes

    # The other analysis sections keep working on the same sequence.
    assert metric_value(app, "Selected sequence length") == "15 nt"
    assert metric_value(app, "Overall GC content") == "26.67 %"


def test_reverse_orf_coordinates_are_shown_on_the_input_sequence() -> None:
    app = start_app()
    app.text_area[0].set_value(REVERSE_ORF_SEQUENCE)
    analyse(app)

    assert not app.exception
    assert metric_value(app, "ORFs found") == "1"
    assert metric_value(app, "Forward strand") == "0"
    assert metric_value(app, "Reverse strand") == "1"

    # One-based inclusive positions 5..13, not reverse-complement positions.
    assert "ORF-1.1 — 5..13 · 9 nt · 2 aa" in expander_labels(app)
    assert "ATGAAATAA" in displayed_codes(app)
    assert "MK" in displayed_codes(app)


def test_two_orfs_in_one_frame_are_listed_separately() -> None:
    app = start_app()
    app.text_area[0].set_value(TWO_ORF_SEQUENCE)
    analyse(app)

    assert metric_value(app, "ORFs found") == "2"
    labels = expander_labels(app)
    assert "ORF+1.1 — 1..9 · 9 nt · 2 aa" in labels
    assert "ORF+1.2 — 13..21 · 9 nt · 2 aa" in labels

    table = orf_table(app)
    assert list(table["ORF"]) == ["ORF+1.1", "ORF+1.2"]
    assert list(table["Protein"]) == ["MK", "MP"]


def test_sequence_without_orfs_explains_the_empty_result() -> None:
    app = start_app()
    app.text_area[0].set_value(NO_ORF_SEQUENCE)
    analyse(app)

    assert not app.exception
    assert metric_value(app, "ORFs found") == "0"
    assert metric_value(app, "Longest ORF") == "none"

    messages = " ".join(element.value for element in app.info)
    assert "No complete open reading frames" in messages

    # Only the explanation expander remains: no ORF cards and no empty table.
    assert not any(label.startswith("ORF") for label in expander_labels(app))
    assert not any("ORF" in element.value.columns for element in app.dataframe)


def test_fasta_upload_drives_orf_detection() -> None:
    app = start_app()
    app.radio[0].set_value(FASTA_MODE).run()
    app.file_uploader[0].upload(
        "coding.fasta", b">coding_sequence demo\nAAAATGAAATAACCC\n"
    )
    analyse(app)

    assert not app.exception
    assert metric_value(app, "ORFs found") == "1"
    assert "ORF+1.1 — 4..12 · 9 nt · 2 aa" in expander_labels(app)
    assert "ATGAAATAA" in displayed_codes(app)

    captions = " ".join(element.value for element in app.caption)
    assert "coding_sequence" in captions


def test_txt_upload_drives_orf_detection() -> None:
    app = start_app()
    app.radio[0].set_value(TXT_MODE).run()
    app.file_uploader[0].upload("coding.txt", ORF_SEQUENCE.encode())
    analyse(app)

    assert not app.exception
    assert metric_value(app, "ORFs found") == "1"
    assert "ORF+1.1 — 4..12 · 9 nt · 2 aa" in expander_labels(app)


def test_switching_fasta_records_updates_orf_results_with_every_section() -> None:
    app = start_app()
    app.radio[0].set_value(FASTA_MODE).run()
    app.file_uploader[0].upload("multi.fasta", MULTI_RECORD_FASTA)
    analyse(app)

    assert not app.exception
    options = list(app.selectbox[0].options)
    assert options == [
        "Record 1: no_orf (9 nt)",
        "Record 2: with_orf (15 nt)",
    ]

    # First record has no ORF and is active until another is chosen.
    assert metric_value(app, "ORFs found") == "0"
    assert metric_value(app, "Selected sequence length") == "9 nt"

    app.selectbox[0].set_value(options[1]).run()

    assert not app.exception
    assert metric_value(app, "ORFs found") == "1"
    assert metric_value(app, "Selected sequence length") == "15 nt"
    assert metric_value(app, "Sequence length") == "15 nt"
    assert "ATGAAATAA" in displayed_codes(app)
    # Same 15 nt sequence as the paste test, now chosen from a FASTA record.
    assert metric_value(app, "Overall GC content") == "26.67 %"

    # Switching back must update ORF results too, not keep the old ones.
    app.selectbox[0].set_value(options[0]).run()

    assert metric_value(app, "ORFs found") == "0"
    assert metric_value(app, "Selected sequence length") == "9 nt"


def test_invalid_submission_keeps_the_previous_orf_results() -> None:
    app = start_app()
    app.text_area[0].set_value(ORF_SEQUENCE)
    analyse(app)
    assert metric_value(app, "ORFs found") == "1"

    app.text_area[0].set_value("ATGX")
    analyse(app)

    errors = " ".join(element.value for element in app.error)
    assert "Invalid DNA character" in errors
    assert metric_value(app, "ORFs found") == "1"
    assert "ATGAAATAA" in displayed_codes(app)
