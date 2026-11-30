"""Tests for DNA complement and reverse complement generation.

Every rule tested here is a biological rule, not an implementation detail:
base pairing, IUPAC ambiguity pairs and the fact that applying the reverse
complement twice returns the original sequence.
"""

import pytest

from src.sequence_transformations import (
    SequenceTransformation,
    complement_sequence,
    reverse_complement_sequence,
    transform_sequence,
)
from src.sequence_validator import EmptySequenceError, InvalidSequenceError

# A sequence containing every canonical base and every IUPAC ambiguity code.
IUPAC_SAMPLE = "ACGTRYSWKMBDHVN"
IUPAC_COMPLEMENT = "TGCAYRSWMKVHDBN"


class TestComplementSequence:
    """The complement keeps the original order and pairs each base."""

    @pytest.mark.parametrize(
        ("sequence", "expected"),
        [
            ("A", "T"),
            ("T", "A"),
            ("G", "C"),
            ("C", "G"),
            ("ATGC", "TACG"),
            ("GGGCCC", "CCCGGG"),
            ("ACGTACGT", "TGCATGCA"),
        ],
    )
    def test_canonical_bases(self, sequence: str, expected: str) -> None:
        assert complement_sequence(sequence) == expected

    @pytest.mark.parametrize(
        ("ambiguous_base", "expected"),
        [
            ("R", "Y"),
            ("Y", "R"),
            ("S", "S"),
            ("W", "W"),
            ("K", "M"),
            ("M", "K"),
            ("B", "V"),
            ("V", "B"),
            ("D", "H"),
            ("H", "D"),
            ("N", "N"),
        ],
    )
    def test_ambiguous_bases_pair_correctly(
        self, ambiguous_base: str, expected: str
    ) -> None:
        assert complement_sequence(ambiguous_base) == expected

    def test_mixed_sequence_of_every_iupac_code(self) -> None:
        assert complement_sequence(IUPAC_SAMPLE) == IUPAC_COMPLEMENT

    def test_lowercase_input_is_normalised_to_uppercase(self) -> None:
        assert complement_sequence("atgc") == "TACG"
        assert complement_sequence("acgtn") == "TGCAN"

    def test_whitespace_is_removed_before_complementing(self) -> None:
        assert complement_sequence("  atg\ncgt\tACGT  ") == "TACGCATGCA"

    def test_length_is_preserved(self) -> None:
        sequence = "ACGTRYSWKMBDHVN"
        assert len(complement_sequence(sequence)) == len(sequence)

    def test_applying_complement_twice_returns_the_normalised_original(self) -> None:
        original = "  atg cgt\nryswkmbdhvn  "
        once = complement_sequence(original)
        assert complement_sequence(once) == "ATGCGTRYSWKMBDHVN"

    def test_empty_sequence_is_rejected(self) -> None:
        with pytest.raises(EmptySequenceError):
            complement_sequence("")

    def test_whitespace_only_sequence_is_rejected(self) -> None:
        with pytest.raises(EmptySequenceError):
            complement_sequence("  \n\t ")

    @pytest.mark.parametrize("bad_letter", ["X", "U", "1", "-"])
    def test_invalid_characters_are_rejected(self, bad_letter: str) -> None:
        with pytest.raises(InvalidSequenceError):
            complement_sequence(f"ATGC{bad_letter}TTA")

    def test_non_string_input_raises_type_error(self) -> None:
        with pytest.raises(TypeError):
            complement_sequence(None)  # type: ignore[arg-type]


class TestReverseComplementSequence:
    """The reverse complement reverses the order as well as the pairing."""

    @pytest.mark.parametrize(
        ("sequence", "expected"),
        [
            ("A", "T"),
            ("T", "A"),
            ("G", "C"),
            ("C", "G"),
            ("ATGC", "GCAT"),
            ("AACGTT", "AACGTT"),
            ("TTACGG", "CCGTAA"),
        ],
    )
    def test_canonical_bases(self, sequence: str, expected: str) -> None:
        assert reverse_complement_sequence(sequence) == expected

    def test_mixed_sequence_of_every_iupac_code(self) -> None:
        assert reverse_complement_sequence(IUPAC_SAMPLE) == "NBDHVKMWSRYACGT"

    def test_reverse_complement_is_the_reversed_complement(self) -> None:
        complement = complement_sequence(IUPAC_SAMPLE)
        assert reverse_complement_sequence(IUPAC_SAMPLE) == complement[::-1]

    def test_a_palindromic_restriction_site_is_unchanged(self) -> None:
        # EcoRI's recognition site is its own reverse complement; this is the
        # property molecular biologists rely on when looking for such sites.
        assert reverse_complement_sequence("GAATTC") == "GAATTC"

    def test_lowercase_input_is_normalised_to_uppercase(self) -> None:
        assert reverse_complement_sequence("atgcn") == "NGCAT"

    def test_whitespace_is_removed_before_reverse_complementing(self) -> None:
        assert reverse_complement_sequence("  atg\ncgt  ") == "ACGCAT"

    def test_empty_sequence_is_rejected(self) -> None:
        with pytest.raises(EmptySequenceError):
            reverse_complement_sequence("")

    def test_invalid_characters_are_rejected(self) -> None:
        with pytest.raises(InvalidSequenceError):
            reverse_complement_sequence("ATGCX")

    def test_single_ambiguous_nucleotide_complements_to_itself(self) -> None:
        assert reverse_complement_sequence("N") == "N"

    @pytest.mark.parametrize(
        "sequence",
        [
            "ATGC",
            "atgc",
            "ACGTRYSWKMBDHVN",
            "  atg cgt\nryswkmbdhvn  ",
            "GAATTC",
            "A",
        ],
    )
    def test_applying_reverse_complement_twice_restores_the_original(
        self, sequence: str
    ) -> None:
        normalized = "".join(sequence.split()).upper()
        assert reverse_complement_sequence(
            reverse_complement_sequence(sequence)
        ) == normalized

    def test_non_string_input_raises_type_error(self) -> None:
        with pytest.raises(TypeError):
            reverse_complement_sequence(123)  # type: ignore[arg-type]


class TestTransformSequence:
    """The combined helper returns all three forms consistently."""

    def test_fields_match_the_individual_functions(self) -> None:
        result = transform_sequence(IUPAC_SAMPLE)

        assert result.original == IUPAC_SAMPLE
        assert result.complement == complement_sequence(IUPAC_SAMPLE)
        assert result.reverse_complement == reverse_complement_sequence(IUPAC_SAMPLE)

    def test_returns_a_frozen_sequence_transformation(self) -> None:
        result = transform_sequence("atgc")

        assert isinstance(result, SequenceTransformation)
        with pytest.raises(AttributeError):
            result.original = "TACG"  # frozen dataclass

    def test_length_counts_the_normalised_nucleotides(self) -> None:
        result = transform_sequence("  atg\ncgt  ")

        assert result.length == 6
        assert len(result.original) == len(result.complement) == 6

    def test_output_is_uppercase_and_whitespace_free(self) -> None:
        result = transform_sequence("  atgc rysw kmbdhvn  ")

        for value in (result.original, result.complement, result.reverse_complement):
            assert value == value.upper()
            assert not any(character.isspace() for character in value)

    def test_empty_sequence_is_rejected(self) -> None:
        with pytest.raises(EmptySequenceError):
            transform_sequence("   ")

    def test_invalid_characters_are_rejected(self) -> None:
        with pytest.raises(InvalidSequenceError):
            transform_sequence("ATGCU")
