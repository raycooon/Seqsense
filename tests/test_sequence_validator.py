"""Tests for src/sequence_validator.py.

These tests pin down two rules that the rest of SeqSense relies on:

1. Whitespace and letter case are formatting, so they are removed.
2. Ambiguous IUPAC codes are valid DNA, while any other character is an error
   that must be reported — never replaced.
"""

import pytest

from src.sequence_validator import (
    AMBIGUOUS_BASES,
    CANONICAL_BASES,
    EmptySequenceError,
    InvalidSequenceError,
    clean_sequence_text,
    validate_sequence,
)


# --- Cleaning ---------------------------------------------------------------

def test_clean_removes_spaces_tabs_and_line_breaks():
    messy_text = "  atg cgt\nAC\tGT\r\n"

    assert clean_sequence_text(messy_text) == "ATGCGTACGT"


def test_clean_uppercases_lowercase_input():
    assert clean_sequence_text("acgtn") == "ACGTN"


def test_clean_leaves_already_clean_sequence_unchanged():
    assert clean_sequence_text("ATGCGT") == "ATGCGT"


@pytest.mark.parametrize("empty_input", ["", " ", "\n\t\r\n", "   \n   "])
def test_clean_rejects_input_without_nucleotides(empty_input):
    with pytest.raises(EmptySequenceError) as error:
        clean_sequence_text(empty_input)

    assert "empty" in str(error.value).lower()


def test_clean_rejects_non_string_input():
    # Passing the wrong type is a programming mistake, not bad user input,
    # so it raises TypeError instead of a sequence error.
    with pytest.raises(TypeError):
        clean_sequence_text(None)


# --- Valid sequences --------------------------------------------------------

def test_validate_returns_cleaned_uppercase_sequence():
    result = validate_sequence("  atg cgt\n")

    assert result.sequence == "ATGCGT"
    assert result.length == 6
    assert result.canonical_count == 6
    assert result.ambiguous_count == 0


def test_validate_counts_canonical_bases():
    result = validate_sequence("AACCGGTTA")

    assert result.canonical_count == 9
    assert result.ambiguous_count == 0


@pytest.mark.parametrize("letter", sorted(AMBIGUOUS_BASES))
def test_validate_accepts_each_ambiguous_code(letter):
    result = validate_sequence(letter)

    assert result.sequence == letter
    assert result.canonical_count == 0
    assert result.ambiguous_count == 1
    assert result.ambiguous_letters == (letter,)


def test_validate_reports_ambiguous_letters_sorted_and_unique():
    result = validate_sequence("NNNRYACGT")

    # N appears three times but is listed once; letters are sorted.
    assert result.ambiguous_letters == ("N", "R", "Y")
    assert result.ambiguous_count == 5
    assert result.canonical_count == 4


def test_has_ambiguous_bases_flag():
    assert validate_sequence("ACGT").has_ambiguous_bases is False
    assert validate_sequence("ACGTN").has_ambiguous_bases is True


@pytest.mark.parametrize("sequence", ["ACGT", "ACGTN", "NNNN", "acgtryswkmbdhv"])
def test_canonical_and_ambiguous_counts_add_up_to_length(sequence):
    result = validate_sequence(sequence)

    assert result.canonical_count + result.ambiguous_count == result.length


def test_all_valid_letters_together_are_accepted():
    # ACGT plus every IUPAC ambiguity code, exactly once.
    result = validate_sequence("".join(sorted(CANONICAL_BASES)) + "".join(sorted(AMBIGUOUS_BASES)))

    assert result.ambiguous_count == len(AMBIGUOUS_BASES)
    assert result.canonical_count == len(CANONICAL_BASES)


# --- Invalid sequences ------------------------------------------------------

def test_invalid_letter_is_reported_with_its_position():
    with pytest.raises(InvalidSequenceError) as error:
        validate_sequence("ACGTX")

    message = str(error.value)
    assert "'X'" in message
    assert "position(s) 5" in message
    assert error.value.invalid_letters == ("X",)


def test_positions_are_counted_after_whitespace_is_removed():
    # "ACG TX" has X at human position 5, not 6.
    with pytest.raises(InvalidSequenceError) as error:
        validate_sequence("ACG TX")

    assert "position(s) 5" in str(error.value)


def test_every_invalid_letter_is_named():
    with pytest.raises(InvalidSequenceError) as error:
        validate_sequence("AXC!T")

    assert error.value.invalid_letters == ("!", "X")
    assert "'!'" in str(error.value)
    assert "'X'" in str(error.value)


def test_invalid_message_lists_the_allowed_alphabet():
    with pytest.raises(InvalidSequenceError) as error:
        validate_sequence("ACGTZ")

    message = str(error.value)
    assert "IUPAC" in message
    assert "A, C, G, T" in message


def test_uracil_gets_an_rna_specific_hint():
    with pytest.raises(InvalidSequenceError) as error:
        validate_sequence("ACGU")

    message = str(error.value)
    assert "RNA" in message
    assert "written as T" in message


def test_gap_characters_are_not_silently_accepted():
    # "-" means a gap in an alignment, not a nucleotide, so it is invalid
    # for a single sequence.
    with pytest.raises(InvalidSequenceError):
        validate_sequence("ACGT-ACGT")


def test_sequence_errors_are_value_errors():
    # Callers may catch ValueError for any unusable input.
    with pytest.raises(ValueError):
        validate_sequence("ACGT1")
