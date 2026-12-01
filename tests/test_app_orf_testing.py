"""Integration tests for the ORF Testing & Validation panel.

The biology and comparison rules are covered by ``tests/test_orf_testing.py``.
These tests run the real ``app.py`` and check that the panel is present, that
its button runs the twelve cases, and that its dashboard and PASS/FAIL details
are displayed without disturbing normal sequence analysis.
"""

from pathlib import Path

from streamlit.testing.v1 import AppTest

APP_PATH = Path(__file__).resolve().parents[1] / "app.py"

ORF_SEQUENCE = "AAAATGAAATAACCC"


def start_app() -> AppTest:
    """Run the page in its default state."""
    app = AppTest.from_file(APP_PATH, default_timeout=120)
    app.run()
    assert not app.exception
    return app


def run_tests(app: AppTest) -> AppTest:
    """Click the panel's run button and return the rerun page."""
    button = next(
        element for element in app.button if element.label == "Run all ORF tests"
    )
    button.click()
    app.run()
    return app


def metric_value(app: AppTest, label: str) -> str:
    """Return the value of the metric with ``label``."""
    return next(element.value for element in app.metric if element.label == label)


def panel_expander_labels(app: AppTest) -> list[str]:
    """Every PASS/FAIL case expander in the validation panel."""
    return [
        element.label
        for element in app.expander
        if "PASS —" in element.label or "FAIL —" in element.label
    ]


def test_panel_is_present_before_running() -> None:
    app = start_app()

    assert "ORF Testing & Validation" in [
        element.value for element in app.subheader
    ]
    assert any(
        element.label == "Run all ORF tests" for element in app.button
    )
    assert any(
        "Click **Run all ORF tests**" in element.value for element in app.info
    )
    # Nothing has been run yet, so there are no result metrics.
    assert not any(
        element.label == "Total tests" for element in app.metric
    )


def test_running_all_tests_shows_a_passing_dashboard() -> None:
    app = run_tests(start_app())

    assert not app.exception
    assert metric_value(app, "Total tests") == "12"
    assert metric_value(app, "Passed tests") == "12"
    assert metric_value(app, "Failed tests") == "0"
    assert metric_value(app, "Overall pass rate") == "100.0 %"

    messages = " ".join(element.value for element in app.success)
    assert "All 12 predefined ORF tests passed" in messages

    dashboard = next(
        element.value
        for element in app.dataframe
        if "Test case" in element.value.columns
    )
    assert len(dashboard) == 12
    assert list(dashboard["Status"]) == ["PASS"] * 12
    assert list(dashboard["Expected ORFs"]) == [1, 1, 0, 2, 1, 0, 1, 1, 1, 1, 1, 1]
    assert list(dashboard["Actual ORFs"]) == [1, 1, 0, 2, 1, 0, 1, 1, 1, 1, 1, 1]


def test_each_test_case_has_a_pass_expander() -> None:
    app = run_tests(start_app())
    labels = panel_expander_labels(app)

    assert len(labels) == 12
    assert labels[0] == "✅ PASS — 1. Basic forward-strand ORF"
    assert labels[1] == "✅ PASS — 2. Reverse-strand ORF"
    assert labels[-1] == "✅ PASS — 12. Reading frame -3"
    assert all(label.startswith("✅ PASS") for label in labels)


def test_panel_shows_expected_and_actual_tables() -> None:
    app = run_tests(start_app())

    # Expected/actual tables and the comparison table all contain the
    # requested ORF fields.
    detail_tables = [
        element.value
        for element in app.dataframe
        if "DNA" in element.value.columns
        and "Start (1-based)" in element.value.columns
    ]
    assert detail_tables
    assert all("Protein" in table.columns for table in detail_tables)

    comparison_tables = [
        element.value
        for element in app.dataframe
        if "Field" in element.value.columns and "Expected" in element.value.columns
    ]
    assert len(comparison_tables) == 12
    assert all(set(table["Status"]) == {"PASS"} for table in comparison_tables)


def test_panel_does_not_change_normal_sequence_analysis() -> None:
    app = start_app()
    app.text_area[0].set_value(ORF_SEQUENCE)
    button = next(
        element for element in app.button if element.label == "Analyse Sequence"
    )
    button.click()
    app.run()

    assert not app.exception
    assert metric_value(app, "ORFs found") == "1"
    assert metric_value(app, "Selected sequence length") == "15 nt"

    run_tests(app)

    assert not app.exception
    assert metric_value(app, "ORFs found") == "1"
    assert metric_value(app, "Selected sequence length") == "15 nt"
    assert metric_value(app, "Total tests") == "12"
    assert metric_value(app, "Passed tests") == "12"


def test_invalid_sequence_does_not_break_the_testing_panel() -> None:
    app = start_app()
    app.text_area[0].set_value("ATGX")
    button = next(
        element for element in app.button if element.label == "Analyse Sequence"
    )
    button.click()
    app.run()

    assert not app.exception
    errors = " ".join(element.value for element in app.error)
    assert "Invalid DNA character" in errors

    run_tests(app)

    assert not app.exception
    assert metric_value(app, "Total tests") == "12"
    assert metric_value(app, "Passed tests") == "12"
