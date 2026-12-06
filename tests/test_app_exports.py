"""Integration tests for the Phase 8 Export & Reports tab.

The file contents are covered by ``test_export_data`` and
``test_report_generator``; these tests check that the Streamlit page offers the
right downloads for the active sequence and hides ORF exports when there are no
ORFs.
"""

from pathlib import Path

from streamlit.testing.v1 import AppTest

APP_PATH = Path(__file__).resolve().parents[1] / "app.py"

NO_ORF_SEQUENCE = "AAACCCGGG"


def start_app() -> AppTest:
    """Run the page in its default state."""
    app = AppTest.from_file(APP_PATH, default_timeout=120)
    app.run()
    assert not app.exception
    return app


def analyse(app: AppTest) -> AppTest:
    """Paste the current text and submit the form."""
    next(
        element for element in app.button if element.label == "Analyse Sequence"
    ).click()
    app.run()
    return app


def download_labels(app: AppTest) -> list[str]:
    """Every download button currently offered by the page."""
    return [element.label for element in app.get("download_button")]


def test_export_tab_is_added_without_removing_the_six_analysis_tabs() -> None:
    app = start_app()

    assert [tab.label for tab in app.tabs] == [
        "Overview",
        "Nucleotide Frequency",
        "GC Content",
        "Reverse Complement",
        "ORF Detection",
        "ORF Validation",
        "Export & Reports",
    ]


def test_default_example_offers_every_csv_and_fasta_download() -> None:
    app = start_app()

    assert download_labels(app) == [
        "Nucleotide frequency",
        "GC content",
        "ORF results",
        "Original DNA",
        "Complement",
        "Reverse complement",
        "ORF nucleotides",
        "ORF proteins",
    ]


def test_pdf_is_prepared_on_request_and_then_downloadable() -> None:
    app = start_app()
    assert "Download PDF report" not in download_labels(app)

    next(
        element
        for element in app.button
        if element.label == "Prepare PDF report"
    ).click()
    app.run()

    assert not app.exception
    assert "Download PDF report" in download_labels(app)


def test_orf_exports_are_hidden_when_no_orf_is_detected() -> None:
    app = start_app()
    app.text_area[0].set_value(NO_ORF_SEQUENCE)
    analyse(app)

    labels = download_labels(app)

    assert "ORF results" not in labels
    assert "ORF nucleotides" not in labels
    assert "ORF proteins" not in labels
    assert "Nucleotide frequency" in labels
    assert "Original DNA" in labels

    notices = " ".join(element.value for element in app.info)
    assert "ORF nucleotide and protein FASTA files are not offered" in notices


def test_empty_orf_report_can_still_be_prepared() -> None:
    app = start_app()
    app.text_area[0].set_value(NO_ORF_SEQUENCE)
    analyse(app)

    next(
        element
        for element in app.button
        if element.label == "Prepare PDF report"
    ).click()
    app.run()

    assert not app.exception
    assert "Download PDF report" in download_labels(app)
