"""Tests for nucleotide frequency analysis (Phase 3).

The tests are written around biologically meaningful examples: an even
sequence, an unbalanced sequence, sequences containing IUPAC ambiguity codes,
and the real example FASTA file shipped with the project.
"""

from dataclasses import FrozenInstanceError

import pytest

from src.nucleotide_analysis import (
    CANONICAL_BASES,
    TABLE_COLUMNS,
    NucleotideAnalysis,
    NucleotideFrequency,
    analyse_nucleotide_frequency,
)
from src.sequence_loader import load_sequence_from_path
from src.sequence_validator import EmptySequenceError, InvalidSequenceError


# --- Counts -----------------------------------------------------------------


def test_counts_each_canonical_base():
    analysis = analyse_nucleotide_frequency("AAAACCCCGGGGTTTT")

    assert analysis.count_of("A") == 4
    assert analysis.count_of("T") == 4
    assert analysis.count_of("G") == 4
    assert analysis.count_of("C") == 4


def test_counts_property_matches_individual_lookups():
    analysis = analyse_nucleotide_frequency("AACCGGTT")

    assert analysis.counts == {"A": 2, "T": 2, "G": 2, "C": 2}


def test_total_length_is_number_of_cleaned_nucleotides():
    assert analyse_nucleotide_frequency("ATGCATGC").length == 8


def test_length_equals_sum_of_all_counts():
    analysis = analyse_nucleotide_frequency("ATGCATGCNN")

    assert sum(analysis.counts.values()) == analysis.length


def test_canonical_and_ambiguous_counts_add_up_to_length():
    analysis = analyse_nucleotide_frequency("ATGCATNNNR")

    assert analysis.canonical_count + analysis.ambiguous_count == analysis.length


def test_absent_canonical_bases_are_reported_with_zero_count():
    analysis = analyse_nucleotide_frequency("AAA")

    assert analysis.count_of("C") == 0
    assert analysis.count_of("G") == 0
    assert analysis.count_of("T") == 0


# --- Percentages ------------------------------------------------------------


def test_even_sequence_gives_twenty_five_percent_per_base():
    analysis = analyse_nucleotide_frequency("ATGC")

    for base in CANONICAL_BASES:
        assert analysis.percentage_of(base) == pytest.approx(25.0)


def test_single_base_sequence_is_one_hundred_percent():
    analysis = analyse_nucleotide_frequency("G")

    assert analysis.percentage_of("G") == pytest.approx(100.0)
    assert analysis.percentage_of("A") == pytest.approx(0.0)


def test_uneven_percentages():
    analysis = analyse_nucleotide_frequency("AAAAT")  # 4 A, 1 T

    assert analysis.percentage_of("A") == pytest.approx(80.0)
    assert analysis.percentage_of("T") == pytest.approx(20.0)


def test_canonical_percentages_use_full_length_when_ambiguity_present():
    # 6 positions, so each of the four canonical bases is 1/6, not 1/4.
    analysis = analyse_nucleotide_frequency("ATGCNN")

    assert analysis.percentage_of("A") == pytest.approx(100 / 6)
    assert analysis.percentage_of("N") == pytest.approx(200 / 6)


def test_all_percentages_sum_to_one_hundred():
    analysis = analyse_nucleotide_frequency("ATGCNRYSW")

    assert sum(analysis.percentages.values()) == pytest.approx(100.0)


def test_percentages_sum_to_one_hundred_without_ambiguity():
    analysis = analyse_nucleotide_frequency("AACCGGTTA")

    assert sum(analysis.percentages.values()) == pytest.approx(100.0)


# --- Ambiguous bases --------------------------------------------------------


def test_ambiguous_bases_are_counted_separately_from_canonical():
    analysis = analyse_nucleotide_frequency("ATGCNN")

    assert analysis.count_of("N") == 2
    assert analysis.ambiguous_count == 2
    assert analysis.canonical_count == 4


def test_ambiguous_letters_are_sorted():
    analysis = analyse_nucleotide_frequency("ANYR")

    assert analysis.ambiguous_letters == ("N", "R", "Y")


def test_ambiguous_flag_true_when_codes_present():
    assert analyse_nucleotide_frequency("ATGCNN").has_ambiguous_bases is True


def test_ambiguous_flag_false_for_plain_acgt():
    analysis = analyse_nucleotide_frequency("ACGTACGT")

    assert analysis.has_ambiguous_bases is False
    assert analysis.ambiguous_frequencies == ()
    assert analysis.ambiguous_letters == ()


def test_only_present_ambiguity_codes_get_rows():
    # R and Y appear; B, D, H, K, M, S, V, W do not and must not clutter the table.
    analysis = analyse_nucleotide_frequency("ARY")

    assert analysis.ambiguous_letters == ("R", "Y")
    assert [row.base for row in analysis.frequencies] == ["A", "T", "G", "C", "R", "Y"]


def test_fully_ambiguous_sequence_has_no_canonical_content():
    analysis = analyse_nucleotide_frequency("NNNN")

    assert analysis.canonical_count == 0
    assert analysis.ambiguous_count == 4
    assert analysis.percentage_of("N") == pytest.approx(100.0)
    for base in CANONICAL_BASES:
        assert analysis.percentage_of(base) == pytest.approx(0.0)


# --- Structure --------------------------------------------------------------


def test_frequencies_start_with_all_four_canonical_bases_in_order():
    analysis = analyse_nucleotide_frequency("ATGCNN")

    assert [row.base for row in analysis.canonical_frequencies] == list(CANONICAL_BASES)


def test_ambiguous_rows_follow_canonical_rows():
    analysis = analyse_nucleotide_frequency("ATNYR")

    bases = [row.base for row in analysis.frequencies]
    assert bases[:4] == list(CANONICAL_BASES)
    assert bases[4:] == ["N", "R", "Y"]


def test_frequency_rows_are_frozen():
    row = analyse_nucleotide_frequency("ATGC").frequencies[0]

    with pytest.raises(FrozenInstanceError):
        row.count = 99  # type: ignore[misc]


def test_analysis_object_is_frozen():
    analysis = analyse_nucleotide_frequency("ATGC")

    with pytest.raises(FrozenInstanceError):
        analysis.length = 1  # type: ignore[misc]


def test_analysis_keeps_cleaned_sequence():
    analysis = analyse_nucleotide_frequency("atg c\nnn")

    assert analysis.sequence == "ATGCNN"


def test_sequence_property_of_result_is_uppercase_and_whitespace_free():
    analysis = analyse_nucleotide_frequency("  aTgC \n")

    assert analysis.sequence == "ATGC"
    assert analysis.length == 4


def test_count_of_letter_outside_analysis_raises():
    analysis = analyse_nucleotide_frequency("ATGC")

    with pytest.raises(ValueError, match="not a base in this analysis"):
        analysis.count_of("N")  # no N in this sequence, so no row exists


def test_count_of_invalid_letter_raises():
    analysis = analyse_nucleotide_frequency("ATGC")

    with pytest.raises(ValueError, match="not a base in this analysis"):
        analysis.count_of("X")


def test_percentage_of_unknown_letter_raises():
    analysis = analyse_nucleotide_frequency("ATGC")

    with pytest.raises(ValueError, match="not a base in this analysis"):
        analysis.percentage_of("X")


# --- Input handling ---------------------------------------------------------


def test_lowercase_input_is_accepted():
    analysis = analyse_nucleotide_frequency("aaaat")

    assert analysis.sequence == "AAAAT"
    assert analysis.count_of("A") == 4


def test_whitespace_is_ignored():
    analysis = analyse_nucleotide_frequency("ATG C\nGT\tAC")

    assert analysis.length == 8
    assert sum(analysis.counts.values()) == 8


def test_empty_sequence_raises():
    with pytest.raises(EmptySequenceError):
        analyse_nucleotide_frequency("")


def test_whitespace_only_sequence_raises():
    with pytest.raises(EmptySequenceError):
        analyse_nucleotide_frequency(" \n\t ")


def test_invalid_character_raises_instead_of_counting_as_unknown():
    with pytest.raises(InvalidSequenceError) as error:
        analyse_nucleotide_frequency("ATGX")

    assert "X" in error.value.invalid_letters


def test_analysis_returns_expected_type():
    assert isinstance(analyse_nucleotide_frequency("ATGC"), NucleotideAnalysis)
    assert isinstance(analyse_nucleotide_frequency("ATGC").frequencies[0], NucleotideFrequency)


# --- Frequency table --------------------------------------------------------


def test_table_has_expected_columns():
    table = analyse_nucleotide_frequency("ATGC").to_dataframe()

    assert list(table.columns) == list(TABLE_COLUMNS)


def test_table_has_one_row_per_canonical_base():
    table = analyse_nucleotide_frequency("ATGC").to_dataframe()

    assert len(table) == 4
    assert list(table["Base"]) == list(CANONICAL_BASES)


def test_table_adds_rows_for_ambiguity_codes():
    table = analyse_nucleotide_frequency("ATGCNN").to_dataframe()

    assert len(table) == 5
    assert list(table["Base"]) == ["A", "T", "G", "C", "N"]


def test_table_type_column_marks_ambiguous_rows():
    table = analyse_nucleotide_frequency("ATGCNN").to_dataframe()
    types = dict(zip(table["Base"], table["Type"]))

    assert types["A"] == "canonical"
    assert types["N"] == "ambiguous"


def test_table_counts_sum_to_sequence_length():
    table = analyse_nucleotide_frequency("ATGCNNATGCNN").to_dataframe()

    assert int(table["Count"].sum()) == 12


def test_table_percentages_sum_to_one_hundred():
    table = analyse_nucleotide_frequency("ATGCNRYSW").to_dataframe()

    # The table rounds each row to 2 decimals, so with 8 rows the sum can be
    # off by up to 8 * 0.005. The exact percentages (tested above) still total
    # 100, which is why the analysis object keeps them unrounded.
    assert float(table["Percentage (%)"].sum()) == pytest.approx(100.0, abs=0.05)


def test_table_rounds_percentages_to_two_decimals():
    table = analyse_nucleotide_frequency("AAT").to_dataframe()
    percentages = dict(zip(table["Base"], table["Percentage (%)"]))

    assert percentages["A"] == 66.67
    assert percentages["T"] == 33.33


def test_table_percentage_uses_full_length_not_canonical_length():
    table = analyse_nucleotide_frequency("ATGCNN").to_dataframe()
    percentages = dict(zip(table["Base"], table["Percentage (%)"]))

    assert percentages["A"] == 16.67
    assert percentages["N"] == 33.33


def test_table_is_a_new_object_each_call():
    analysis = analyse_nucleotide_frequency("ATGC")

    assert analysis.to_dataframe() is not analysis.to_dataframe()


def test_table_rounding_error_stays_within_half_a_hundredth_per_row():
    analysis = analyse_nucleotide_frequency("ATGCNRYSW")
    table = analysis.to_dataframe()

    for row, exact in zip(table.to_dict("records"), analysis.frequencies):
        assert abs(row["Percentage (%)"] - exact.percentage) <= 0.005 + 1e-9


# --- Integration with the Phase 2 loader -----------------------------------


@pytest.fixture(scope="module")
def example_analysis() -> NucleotideAnalysis:
    example = load_sequence_from_path("data/example.fasta")
    return analyse_nucleotide_frequency(example.sequence)


def test_example_file_length_matches_loader(example_analysis):
    assert example_analysis.length == 114


def test_example_file_counts(example_analysis):
    # Counted from data/example.fasta: A27 T28 G32 C27 = 114 nt.
    assert example_analysis.counts == {"A": 27, "T": 28, "G": 32, "C": 27}


def test_example_file_has_no_ambiguous_bases(example_analysis):
    assert example_analysis.has_ambiguous_bases is False
    assert example_analysis.ambiguous_count == 0


def test_example_file_percentages_match_counts(example_analysis):
    assert example_analysis.percentage_of("G") == pytest.approx(32 / 114 * 100)
    assert sum(example_analysis.percentages.values()) == pytest.approx(100.0)
