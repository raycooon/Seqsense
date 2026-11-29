"""Tests for overall and sliding-window GC content analysis (Phase 4).

Every test states the expected number explicitly (or derives it from a plain
count) so a regression in the GC rule shows up as a wrong number, not just a
failed comparison.
"""

from dataclasses import FrozenInstanceError
from pathlib import Path

import pandas as pd
import pytest

from src.gc_analysis import (
    WINDOW_COLUMNS,
    GCAnalysis,
    analyse_gc_content,
)
from src.sequence_loader import load_sequence_from_path
from src.sequence_validator import EmptySequenceError, InvalidSequenceError

EXAMPLE_SEQUENCE_PATH = Path("data/example.fasta")


@pytest.fixture
def example_sequence() -> str:
    """The bundled 114 nt synthetic sequence (A27 T28 G32 C27)."""
    return load_sequence_from_path(EXAMPLE_SEQUENCE_PATH).sequence


# --- Overall GC content -----------------------------------------------------


def test_example_sequence_overall_gc(example_sequence):
    analysis = analyse_gc_content(example_sequence)

    # G 32 + C 27 = 59 of 114 canonical bases.
    assert analysis.gc_count == 59
    assert analysis.canonical_count == 114
    assert analysis.ambiguous_count == 0
    assert analysis.gc_percentage == pytest.approx(59 / 114 * 100)


def test_example_sequence_gc_percentage_is_about_51_point_8(example_sequence):
    analysis = analyse_gc_content(example_sequence)

    assert round(analysis.gc_percentage, 1) == 51.8


def test_high_gc_sequence_is_one_hundred_percent():
    analysis = analyse_gc_content("GCGCGCGCGC")

    assert analysis.gc_count == 10
    assert analysis.canonical_count == 10
    assert analysis.gc_percentage == 100.0


def test_low_gc_sequence_is_zero_percent():
    analysis = analyse_gc_content("ATATATATAT")

    assert analysis.gc_count == 0
    assert analysis.canonical_count == 10
    assert analysis.gc_percentage == 0.0
    assert analysis.at_count == 10


def test_equal_gc_and_at_content_is_fifty_percent():
    analysis = analyse_gc_content("ACGT")

    assert analysis.gc_count == 2
    assert analysis.at_count == 2
    assert analysis.gc_percentage == 50.0


@pytest.mark.parametrize("sequence", ["GGCCATAT", "ATGCATGC", "ACGTACGT"])
def test_balanced_sequences_are_fifty_percent(sequence):
    assert analyse_gc_content(sequence).gc_percentage == 50.0


def test_only_g_and_c_are_counted_as_gc():
    analysis = analyse_gc_content("GGGAAACCC")

    assert analysis.gc_count == 6
    assert analysis.canonical_count == 9
    assert analysis.gc_percentage == pytest.approx(66.6666666667)


# --- Ambiguous bases and the denominator -----------------------------------


def test_ambiguous_bases_are_excluded_from_the_denominator():
    # The full sequence is 8 nt, but only four positions name a base, so the
    # denominator is 4 and the answer is 50 %, not 25 %.
    analysis = analyse_gc_content("ACGTNNNN")

    assert analysis.length == 8
    assert analysis.canonical_count == 4
    assert analysis.ambiguous_count == 4
    assert analysis.gc_count == 2
    assert analysis.gc_percentage == 50.0


def test_sequence_of_only_ambiguous_bases_has_no_defined_gc():
    analysis = analyse_gc_content("NNNN")

    assert analysis.gc_count == 0
    assert analysis.canonical_count == 0
    assert analysis.gc_percentage is None
    assert analysis.is_defined is False


@pytest.mark.parametrize(
    ("sequence", "expected_percentage"),
    [
        # Biopython's gc_fraction would say 60 % and 40 %: it treats S as a GC
        # base and W as an AT base. SeqSense excludes every non-ACGT letter.
        ("ACTGS", 50.0),
        ("ACTGW", 50.0),
        ("GGGGSSSS", 100.0),
        ("ATATWWWW", 0.0),
    ],
)
def test_iupac_codes_never_change_the_gc_calculation(sequence, expected_percentage):
    analysis = analyse_gc_content(sequence)

    assert analysis.gc_percentage == expected_percentage


def test_ambiguous_letters_stay_out_of_the_gc_count():
    analysis = analyse_gc_content("GCNNNN")

    assert analysis.gc_count == 2
    assert analysis.canonical_count == 2
    assert analysis.ambiguous_count == 4
    assert analysis.gc_percentage == 100.0


# --- Input handling ---------------------------------------------------------


@pytest.mark.parametrize("sequence", ["", "   ", "\n\t\r\n"])
def test_empty_sequence_is_reported_not_treated_as_zero(sequence):
    with pytest.raises(EmptySequenceError):
        analyse_gc_content(sequence)


def test_invalid_character_raises_instead_of_being_ignored():
    with pytest.raises(InvalidSequenceError):
        analyse_gc_content("ACGTX")


def test_lowercase_and_whitespace_are_normalised():
    analysis = analyse_gc_content("  ac gt\nNn  ")

    assert analysis.sequence == "ACGTNN"
    assert analysis.gc_count == 2
    assert analysis.canonical_count == 4
    assert analysis.gc_percentage == 50.0


def test_result_is_a_frozen_dataclass(example_sequence):
    analysis = analyse_gc_content(example_sequence)

    assert isinstance(analysis, GCAnalysis)
    with pytest.raises(FrozenInstanceError):
        analysis.gc_count = 0


# --- Sliding window geometry ------------------------------------------------


def test_example_sequence_produces_ten_full_windows(example_sequence):
    analysis = analyse_gc_content(example_sequence, window_size=20, step_size=10)

    assert len(analysis.windows) == 10
    assert [window.start for window in analysis.windows] == list(range(0, 100, 10))
    assert all(window.end == window.start + 20 for window in analysis.windows)
    assert all(window.length == 20 for window in analysis.windows)


def test_window_covers_the_expected_slice_of_the_sequence():
    sequence = "ACGTACGT"
    analysis = analyse_gc_content(sequence, window_size=4, step_size=2)

    slices = [analysis.sequence[window.start : window.end] for window in analysis.windows]
    assert slices == ["ACGT", "GTAC", "ACGT"]


def test_window_positions_are_zero_based_and_end_exclusive():
    analysis = analyse_gc_content("AAAACCCC", window_size=4, step_size=4)

    first = analysis.windows[0]
    assert (first.start, first.end) == (0, 4)
    assert analysis.sequence[first.start : first.end] == "AAAA"

    second = analysis.windows[1]
    assert (second.start, second.end) == (4, 8)
    assert analysis.sequence[second.start : second.end] == "CCCC"


def test_trailing_partial_window_is_dropped():
    # Ten nucleotides with a four-wide window leave a 2 nt fragment at the end;
    # only the full windows 0, 3 and 6 are reported.
    analysis = analyse_gc_content("ACGTACGTAC", window_size=4, step_size=3)

    assert [window.start for window in analysis.windows] == [0, 3, 6]
    assert all(window.length == 4 for window in analysis.windows)
    assert analysis.windows[-1].end == 10


def test_window_that_exactly_fills_the_sequence_is_included():
    analysis = analyse_gc_content("ACGTACGT", window_size=4, step_size=2)

    assert [window.start for window in analysis.windows] == [0, 2, 4]


def test_window_equal_to_sequence_length_gives_one_window():
    analysis = analyse_gc_content("ACGT", window_size=4, step_size=1)

    assert len(analysis.windows) == 1
    assert analysis.windows[0].gc_percentage == 50.0


def test_step_larger_than_window_leaves_gaps():
    analysis = analyse_gc_content("A" * 10 + "G" * 10, window_size=5, step_size=10)

    assert [window.start for window in analysis.windows] == [0, 10]
    assert [window.gc_percentage for window in analysis.windows] == [0.0, 100.0]


def test_window_settings_are_recorded():
    analysis = analyse_gc_content("ACGTACGT", window_size=4, step_size=2)

    assert analysis.window_size == 4
    assert analysis.step_size == 2


def test_no_windows_are_built_unless_requested():
    analysis = analyse_gc_content("ACGT")

    assert analysis.windows == ()
    assert analysis.window_size is None
    assert analysis.step_size is None


# --- Sliding window values --------------------------------------------------


def test_window_percentages_are_calculated_per_window():
    analysis = analyse_gc_content("GGCCATATGGCC", window_size=4, step_size=4)

    assert [window.gc_percentage for window in analysis.windows] == [100.0, 0.0, 100.0]
    assert [window.gc_count for window in analysis.windows] == [4, 0, 4]


def test_window_excludes_ambiguous_bases_from_its_denominator():
    analysis = analyse_gc_content("NNGC", window_size=4, step_size=4)

    window = analysis.windows[0]
    assert window.gc_count == 2
    assert window.canonical_count == 2
    assert window.length == 4
    assert window.gc_percentage == 100.0


def test_window_with_only_ambiguous_bases_is_undefined():
    analysis = analyse_gc_content("NNNN", window_size=2, step_size=2)

    assert [window.gc_percentage for window in analysis.windows] == [None, None]
    assert all(not window.is_defined for window in analysis.windows)
    assert len(analysis.undefined_windows) == 2


def test_defined_and_undefined_windows_can_be_mixed():
    analysis = analyse_gc_content("NNNNGCGC", window_size=4, step_size=4)

    first, second = analysis.windows
    assert first.gc_percentage is None
    assert second.gc_percentage == 100.0
    assert analysis.undefined_windows == (first,)


def test_overall_gc_is_independent_of_the_window_settings(example_sequence):
    overall = analyse_gc_content(example_sequence).gc_percentage
    with_windows = analyse_gc_content(example_sequence, window_size=20, step_size=10)

    assert with_windows.gc_percentage == overall


# --- Window setting validation ---------------------------------------------


def test_window_size_without_step_size_is_rejected():
    with pytest.raises(ValueError, match="together"):
        analyse_gc_content("ACGTACGT", window_size=4)


def test_step_size_without_window_size_is_rejected():
    with pytest.raises(ValueError, match="together"):
        analyse_gc_content("ACGTACGT", step_size=2)


@pytest.mark.parametrize("window_size", [0, -1, -20])
def test_non_positive_window_size_is_rejected(window_size):
    with pytest.raises(ValueError, match="window_size must be at least 1"):
        analyse_gc_content("ACGTACGT", window_size=window_size, step_size=1)


@pytest.mark.parametrize("step_size", [0, -1, -5])
def test_non_positive_step_size_is_rejected(step_size):
    with pytest.raises(ValueError, match="step_size must be at least 1"):
        analyse_gc_content("ACGTACGT", window_size=4, step_size=step_size)


def test_window_larger_than_sequence_is_rejected():
    with pytest.raises(ValueError, match="larger than the sequence"):
        analyse_gc_content("ACGTACGT", window_size=9, step_size=1)


@pytest.mark.parametrize("value", [4.0, "4", None, True])
def test_window_size_must_be_an_integer(value):
    with pytest.raises((TypeError, ValueError)):
        analyse_gc_content("ACGTACGT", window_size=value, step_size=1)


@pytest.mark.parametrize("value", [2.5, True])
def test_step_size_must_be_an_integer(value):
    with pytest.raises((TypeError, ValueError)):
        analyse_gc_content("ACGTACGT", window_size=4, step_size=value)


# --- Window table -----------------------------------------------------------


def test_window_table_columns_are_stable():
    analysis = analyse_gc_content("ACGTACGT", window_size=4, step_size=2)

    assert tuple(analysis.to_dataframe().columns) == WINDOW_COLUMNS


def test_window_table_has_one_row_per_window():
    analysis = analyse_gc_content("ACGTACGT", window_size=4, step_size=2)

    assert len(analysis.to_dataframe()) == 3


def test_window_table_numbers_windows_from_one():
    analysis = analyse_gc_content("ACGTACGT", window_size=4, step_size=2)

    assert list(analysis.to_dataframe()["Window"]) == [1, 2, 3]


def test_window_table_reports_positions_and_percentages():
    analysis = analyse_gc_content("GGCCATATGGCC", window_size=4, step_size=4)
    table = analysis.to_dataframe()

    assert list(table["Start"]) == [0, 4, 8]
    assert list(table["End"]) == [4, 8, 12]
    assert list(table["GC (%)"]) == [100.0, 0.0, 100.0]


def test_window_table_rounds_percentages_for_display():
    analysis = analyse_gc_content("ACGTACGTACGT", window_size=3, step_size=3)
    table = analysis.to_dataframe()

    for exact, shown in zip(analysis.windows, table["GC (%)"]):
        assert shown == round(exact.gc_percentage, 2)


def test_window_table_keeps_undefined_windows_empty():
    analysis = analyse_gc_content("NNNNGCGC", window_size=4, step_size=4)
    table = analysis.to_dataframe()

    assert pd.isna(table.loc[0, "GC (%)"])
    assert table.loc[1, "GC (%)"] == 100.0
