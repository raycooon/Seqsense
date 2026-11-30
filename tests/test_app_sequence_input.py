"""Integration tests for the interactive DNA sequence input.

These tests run the real ``app.py`` with Streamlit's AppTest harness. They check
the wiring between the interface and the existing analysis modules, not the
biology itself; the biological rules are covered by the module test suites.

The integration sequence comes from the Phase 5 acceptance check:

    ATGCCA -> 6 nt, A=2, T=1, G=1, C=2, GC=50 %
    complement          TACGGT
    reverse complement  TGGCAT
"""

from pathlib import Path

from streamlit.testing.v1 import AppTest

APP_PATH = Path(__file__).resolve().parents[1] / "app.py"

PASTE = "Paste sequence"
FASTA_MODE = "Upload FASTA (.fasta, .fa, .fna)"
TXT_MODE = "Upload TXT (.txt)"

SEQUENCE = "ATGCCA"
COMPLEMENT = "TACGGT"
REVERSE_COMPLEMENT = "TGGCAT"

MULTI_RECORD_FASTA = (
    b">first_record first demo record\n"
    b"ACGT\n"
    b">second_record second demo record\n"
    b"ATGCCA\n"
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


def frequency_counts(app: AppTest) -> dict[str, int]:
    """Return the Base -> Count mapping from the nucleotide frequency table."""
    table = app.dataframe[0].value
    return dict(zip(table["Base"], table["Count"]))


def displayed_codes(app: AppTest) -> list[str]:
    """Every code block currently on the page."""
    return [element.value for element in app.code]


def test_bundled_example_is_the_default_before_any_submission() -> None:
    app = start_app()

    assert metric_value(app, "Sequence length") == "114 nt"
    assert not app.selectbox
    assert "Selected sequence length" not in {
        element.label for element in app.metric
    }
    assert any(
        "No custom sequence submitted" in element.value for element in app.caption
    )


def test_pasted_sequence_updates_every_analysis_section() -> None:
    app = start_app()
    # Form widgets are sent when the form is submitted, so set and submit in
    # one step, exactly as a reader clicking the button does.
    app.text_area[0].set_value(SEQUENCE)
    analyse(app)

    assert not app.exception
    assert [element.value for element in app.success] == ["Loaded 1 sequence."]
    assert metric_value(app, "Selected sequence length") == "6 nt"
    assert metric_value(app, "Sequence length") == "6 nt"
    assert frequency_counts(app) == {"A": 2, "T": 1, "G": 1, "C": 2}
    assert metric_value(app, "Overall GC content") == "50.00 %"
    assert metric_value(app, "G + C bases") == "3 of 6 nt"
    assert metric_value(app, "Windows analysed") == "1"

    # Sliding-window table: one window covering the whole 6 nt sequence.
    window_table = app.dataframe[1].value
    assert len(window_table) == 1
    assert window_table.iloc[0]["GC (%)"] == 50.0

    codes = displayed_codes(app)
    assert SEQUENCE in codes
    assert COMPLEMENT in codes
    assert REVERSE_COMPLEMENT in codes


def test_invalid_sequence_shows_an_error_and_keeps_the_previous_analysis() -> None:
    app = start_app()
    app.text_area[0].set_value(SEQUENCE)
    analyse(app)

    app.text_area[0].set_value("ATGX")
    analyse(app)

    errors = " ".join(element.value for element in app.error)
    assert "Invalid DNA character" in errors
    assert "'X' at position(s) 4" in errors

    # The valid sequence must survive the failed submission.
    assert metric_value(app, "Selected sequence length") == "6 nt"
    assert frequency_counts(app) == {"A": 2, "T": 1, "G": 1, "C": 2}
    assert COMPLEMENT in displayed_codes(app)


def test_empty_paste_shows_a_meaningful_error() -> None:
    app = start_app()
    app.text_area[0].set_value("   \n\t ")
    analyse(app)

    errors = " ".join(element.value for element in app.error)
    assert "empty" in errors.lower()
    # Still showing the bundled example.
    assert metric_value(app, "Sequence length") == "114 nt"


def test_fasta_upload_offers_every_record_and_switching_updates_all_sections() -> None:
    app = start_app()
    app.radio[0].set_value(FASTA_MODE).run()
    app.file_uploader[0].upload("multi.fasta", MULTI_RECORD_FASTA)
    analyse(app)

    assert not app.exception
    assert [element.value for element in app.success] == ["Loaded 2 sequences."]

    options = list(app.selectbox[0].options)
    assert options == [
        "Record 1: first_record (4 nt)",
        "Record 2: second_record (6 nt)",
    ]
    assert app.selectbox[0].value == options[0]

    # The first record is active until the reader chooses another one.
    assert metric_value(app, "Selected sequence length") == "4 nt"
    assert frequency_counts(app) == {"A": 1, "T": 1, "G": 1, "C": 1}

    app.selectbox[0].set_value(options[1]).run()

    assert not app.exception
    assert metric_value(app, "Selected sequence length") == "6 nt"
    assert metric_value(app, "Sequence length") == "6 nt"
    assert frequency_counts(app) == {"A": 2, "T": 1, "G": 1, "C": 2}
    assert metric_value(app, "Overall GC content") == "50.00 %"
    assert metric_value(app, "G + C bases") == "3 of 6 nt"

    codes = displayed_codes(app)
    assert SEQUENCE in codes
    assert COMPLEMENT in codes
    assert REVERSE_COMPLEMENT in codes

    # The identifier from the FASTA header is preserved on screen.
    captions = " ".join(element.value for element in app.caption)
    assert "second_record" in captions


def test_txt_upload_uses_the_file_name_as_identifier() -> None:
    app = start_app()
    app.radio[0].set_value(TXT_MODE).run()
    app.file_uploader[0].upload("my_dna.txt", SEQUENCE.encode())
    analyse(app)

    assert not app.exception
    assert metric_value(app, "Selected sequence length") == "6 nt"
    assert frequency_counts(app) == {"A": 2, "T": 1, "G": 1, "C": 2}
    assert COMPLEMENT in displayed_codes(app)
    assert not app.selectbox

    captions = " ".join(element.value for element in app.caption)
    assert "my_dna" in captions


def test_analyse_without_a_file_explains_what_is_missing() -> None:
    app = start_app()
    app.radio[0].set_value(FASTA_MODE).run()
    analyse(app)

    errors = " ".join(element.value for element in app.error)
    assert "Choose a file" in errors
    assert metric_value(app, "Sequence length") == "114 nt"


def test_new_submission_replaces_the_previous_sequence() -> None:
    app = start_app()
    app.text_area[0].set_value(SEQUENCE)
    analyse(app)

    app.text_area[0].set_value("GGCC")
    analyse(app)

    assert metric_value(app, "Selected sequence length") == "4 nt"
    assert metric_value(app, "Sequence length") == "4 nt"
    assert frequency_counts(app) == {"A": 0, "T": 0, "G": 2, "C": 2}
    assert metric_value(app, "Overall GC content") == "100.00 %"
    assert "CCGG" in displayed_codes(app)
    assert "GGCC" in displayed_codes(app)


def test_selected_sequence_survives_a_slider_change() -> None:
    app = start_app()
    app.text_area[0].set_value("ATGCCAATGCCA")
    analyse(app)

    app.slider[0].set_value(3).run()

    assert not app.exception
    assert metric_value(app, "Selected sequence length") == "12 nt"
    assert metric_value(app, "Sequence length") == "12 nt"
    assert metric_value(app, "Windows analysed") == "4"
    assert "ATGCCAATGCCA" in displayed_codes(app)
    assert "TACGGTTACGGT" in displayed_codes(app)
