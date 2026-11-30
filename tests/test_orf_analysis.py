"""Tests for six-frame open reading frame detection.

Every expected value here comes from a hand-built DNA sequence, so the tests
check biological rules rather than whatever the implementation happens to
return:

* the start codon is ATG and the stop codons are TAA, TAG and TGA;
* only complete start-to-first-stop ORFs are reported;
* each strand has three reading frames;
* reverse-strand coordinates refer to the input forward sequence;
* the protein includes the start methionine and excludes the terminal stop;
* ambiguous codons are never definite starts or stops and translate safely.

The small sequences are written with their codon grouping in comments so the
expected ORF boundaries can be read directly.
"""

import pytest

from src.orf_analysis import detect_orfs
from src.sequence_transformations import reverse_complement_sequence
from src.sequence_validator import EmptySequenceError, InvalidSequenceError


class TestSingleCompleteOrf:
    """A sequence with exactly one complete forward-strand ORF."""

    # AAA | ATG AAA TAA | CCC
    SEQUENCE = "AAAATGAAATAACCC"

    def test_one_orf_is_reported(self) -> None:
        analysis = detect_orfs(self.SEQUENCE)

        assert analysis.count == 1
        assert analysis.has_orfs is True
        assert len(analysis.forward_orfs) == 1
        assert analysis.reverse_orfs == ()

    def test_orf_metadata_and_coordinates(self) -> None:
        orf = detect_orfs(self.SEQUENCE).orfs[0]

        assert orf.identifier == "ORF+1.1"
        assert orf.strand == "+"
        assert orf.frame == 1
        assert orf.signed_frame == "+1"

        # Zero-based, half-open internally: positions 3, 4, ... 11.
        assert (orf.start, orf.stop) == (3, 12)
        # Displayed one-based and inclusive: positions 4 ... 12.
        assert orf.start_1based == 4
        assert orf.stop_1based == 12
        assert orf.coordinates_text == "4..12"

    def test_orf_nucleotide_and_protein_lengths(self) -> None:
        orf = detect_orfs(self.SEQUENCE).orfs[0]

        # ATG AAA TAA is 9 nt, but only ATG AAA are translated.
        assert orf.length == 9
        assert orf.protein_length == 2
        assert orf.protein_length == orf.length // 3 - 1

    def test_dna_and_translation(self) -> None:
        orf = detect_orfs(self.SEQUENCE).orfs[0]

        assert orf.dna_sequence == "ATGAAATAA"
        assert orf.protein_sequence == "MK"

    def test_analysis_keeps_the_validated_input(self) -> None:
        analysis = detect_orfs("aaa atg aaa\ntaa ccc")

        assert analysis.sequence == self.SEQUENCE
        assert analysis.count == 1
        assert analysis.orfs[0].dna_sequence == "ATGAAATAA"


class TestMultipleOrfsInOneFrame:
    """Two separate ORFs in the same reading frame."""

    # ATG AAA TAA | GGG | ATG CCC TAG
    SEQUENCE = "ATGAAATAAGGGATGCCCTAG"

    def test_both_orfs_are_reported_in_order(self) -> None:
        analysis = detect_orfs(self.SEQUENCE)

        assert [orf.identifier for orf in analysis.orfs] == [
            "ORF+1.1",
            "ORF+1.2",
        ]
        assert [orf.protein_sequence for orf in analysis.orfs] == ["MK", "MP"]
        assert [orf.start for orf in analysis.orfs] == [0, 12]
        assert [orf.stop for orf in analysis.orfs] == [9, 21]

    def test_reading_frame_is_shared(self) -> None:
        frames = {orf.signed_frame for orf in detect_orfs(self.SEQUENCE).orfs}

        assert frames == {"+1"}


class TestAllThreeForwardFrames:
    """One ORF in each of frames +1, +2 and +3.

    The sequence is the same 10 nt block three times. Because the blocks are
    not a multiple of three long, each ATG falls in a different forward frame.
    """

    SEQUENCE = "ATGAAATAAC" * 3

    def test_each_forward_frame_has_one_orf(self) -> None:
        analysis = detect_orfs(self.SEQUENCE)

        assert [orf.signed_frame for orf in analysis.orfs] == ["+1", "+2", "+3"]
        assert [orf.identifier for orf in analysis.orfs] == [
            "ORF+1.1",
            "ORF+2.1",
            "ORF+3.1",
        ]

    @pytest.mark.parametrize(
        ("frame", "start", "stop"),
        [("+1", 0, 9), ("+2", 10, 19), ("+3", 20, 29)],
    )
    def test_frame_coordinates(self, frame: str, start: int, stop: int) -> None:
        orf = next(
            orf for orf in detect_orfs(self.SEQUENCE).orfs if orf.signed_frame == frame
        )

        assert (orf.start, orf.stop) == (start, stop)
        assert orf.dna_sequence == "ATGAAATAA"
        assert orf.protein_sequence == "MK"

    @pytest.mark.parametrize(
        ("sequence", "expected_frame", "expected_start"),
        [
            # AAT | GAA ATA A ... -> ATG starts at index 1, frame +2.
            ("AATGAAATAA", "+2", 1),
            # AA | TGA AAT AA ... -> ATG starts at index 2, frame +3.
            ("AAATGAAATAA", "+3", 2),
        ],
    )
    def test_start_codon_position_sets_the_frame(
        self, sequence: str, expected_frame: str, expected_start: int
    ) -> None:
        forward_orfs = detect_orfs(sequence).forward_orfs

        assert len(forward_orfs) == 1
        assert forward_orfs[0].signed_frame == expected_frame
        assert forward_orfs[0].start == expected_start


class TestReverseStrand:
    """ORFs read on the reverse strand, with input-sequence coordinates."""

    # CGCG | TTATTTCAT | ATATAT
    # reverse complement of TTATTTCAT is ATGAAATAA
    SEQUENCE = "CGCGTTATTTCATATATAT"

    def test_reverse_orf_is_found(self) -> None:
        analysis = detect_orfs(self.SEQUENCE)

        assert analysis.count == 1
        assert analysis.forward_orfs == ()
        assert len(analysis.reverse_orfs) == 1

        orf = analysis.reverse_orfs[0]
        assert orf.identifier == "ORF-1.1"
        assert orf.strand == "-"
        assert orf.frame == 1
        assert orf.signed_frame == "-1"

    def test_reverse_coordinates_refer_to_the_input_sequence(self) -> None:
        orf = detect_orfs(self.SEQUENCE).orfs[0]

        # The ORF DNA is read 5' to 3' on the reverse strand...
        assert orf.dna_sequence == "ATGAAATAA"
        # ...and corresponds to this piece of the *input* sequence.
        assert (orf.start, orf.stop) == (4, 13)
        assert orf.coordinates_text == "5..13"
        assert self.SEQUENCE[orf.start : orf.stop] == "TTATTTCAT"
        assert (
            reverse_complement_sequence(self.SEQUENCE[orf.start : orf.stop])
            == orf.dna_sequence
        )

    def test_reverse_orf_at_the_sequence_boundary(self) -> None:
        # The reverse complement of TTATTTCAT is exactly ATGAAATAA.
        analysis = detect_orfs("TTATTTCAT")

        orf = analysis.orfs[0]
        assert orf.signed_frame == "-1"
        assert (orf.start, orf.stop) == (0, 9)
        assert orf.coordinates_text == "1..9"

    def test_five_prime_end_is_the_higher_input_coordinate(self) -> None:
        orf = detect_orfs(self.SEQUENCE).orfs[0]

        # The ORF's first base (A of ATG) pairs with the input base at stop - 1.
        assert self.SEQUENCE[orf.stop - 1] == "T"


class TestAllThreeReverseFrames:
    """One ORF in each of frames -1, -2 and -3."""

    # This is the reverse complement of the three-forward-frame sequence above,
    # so its reverse strand contains the same three ORFs.
    SEQUENCE = "GTTATTTCATGTTATTTCATGTTATTTCAT"

    @pytest.mark.parametrize(
        ("frame", "start", "stop", "coordinates"),
        [
            ("-1", 21, 30, "22..30"),
            ("-2", 11, 20, "12..20"),
            ("-3", 1, 10, "2..10"),
        ],
    )
    def test_each_reverse_frame_has_one_orf(
        self, frame: str, start: int, stop: int, coordinates: str
    ) -> None:
        analysis = detect_orfs(self.SEQUENCE)
        orf = next(
            orf for orf in analysis.orfs if orf.signed_frame == frame
        )

        assert (orf.start, orf.stop) == (start, stop)
        assert orf.coordinates_text == coordinates
        assert orf.dna_sequence == "ATGAAATAA"
        assert orf.protein_sequence == "MK"

    def test_all_three_reverse_frames_are_present(self) -> None:
        analysis = detect_orfs(self.SEQUENCE)

        assert [orf.signed_frame for orf in analysis.orfs] == ["-1", "-2", "-3"]
        assert analysis.forward_orfs == ()
        assert len(analysis.reverse_frames) == 3

    def test_reverse_orf_dna_maps_back_to_the_input(self) -> None:
        for orf in detect_orfs(self.SEQUENCE).orfs:
            input_slice = self.SEQUENCE[orf.start : orf.stop]

            assert reverse_complement_sequence(input_slice) == orf.dna_sequence


class TestStartAndStopCodons:
    """Only ATG starts and TAA/TAG/TGA stops are recognised."""

    @pytest.mark.parametrize("stop_codon", ["TAA", "TAG", "TGA"])
    def test_each_stop_codon_ends_an_orf(self, stop_codon: str) -> None:
        analysis = detect_orfs(f"ATGAAA{stop_codon}")

        assert analysis.count == 1
        orf = analysis.orfs[0]
        assert orf.dna_sequence == f"ATGAAA{stop_codon}"
        assert orf.protein_sequence == "MK"
        assert orf.length == 9

    def test_first_in_frame_stop_ends_the_orf(self) -> None:
        # ATG TAA | TAG AAA -> the stop at 3 ends the ORF; TAG starts nothing.
        analysis = detect_orfs("ATGTAATAGAAA")

        assert len(analysis.forward_orfs) == 1
        orf = analysis.forward_orfs[0]
        assert orf.dna_sequence == "ATG TAA".replace(" ", "")
        assert orf.protein_sequence == "M"
        assert (orf.start, orf.stop) == (0, 6)

    @pytest.mark.parametrize("start_codon", ["GTG", "TTG", "CTG", "ATC"])
    def test_non_atg_start_codons_do_not_start_an_orf(
        self, start_codon: str
    ) -> None:
        # AAA | GTG AAA TAA -> GTG is not a start codon.
        analysis = detect_orfs(f"AAA{start_codon}AAATAA")

        assert analysis.count == 0

    def test_stop_codon_must_be_in_the_same_frame(self) -> None:
        # ATG AAA ATA G: the sequence ends with a shifted TAG, not a real stop.
        analysis = detect_orfs("ATGAAAATAG")

        assert analysis.count == 0
        assert analysis.incomplete_start_count == 1

    def test_shortest_complete_orf_is_a_start_and_a_stop(self) -> None:
        orf = detect_orfs("ATGTAA").orfs[0]

        assert orf.length == 6
        assert orf.protein_sequence == "M"
        assert orf.protein_length == 1


class TestNestedOrfs:
    """An in-frame ATG inside another ORF is reported separately."""

    # ATG ATG AAA TAA -> outer ORF starts at 0, nested ORF starts at 3.
    SEQUENCE = "ATGATGAAATAA"

    def test_outer_and_nested_orfs_are_both_reported(self) -> None:
        analysis = detect_orfs(self.SEQUENCE)

        assert [orf.identifier for orf in analysis.orfs] == [
            "ORF+1.1",
            "ORF+1.2",
        ]
        assert [orf.protein_sequence for orf in analysis.orfs] == ["MMK", "MK"]
        assert [(orf.start, orf.stop) for orf in analysis.orfs] == [
            (0, 12),
            (3, 12),
        ]

    def test_nested_orfs_share_the_stop_codon(self) -> None:
        outer, inner = detect_orfs(self.SEQUENCE).orfs

        assert outer.stop == inner.stop
        assert outer.dna_sequence.endswith("TAA")
        assert inner.dna_sequence.endswith("TAA")


class TestAmbiguousNucleotides:
    """IUPAC codes are preserved and never become definite codons."""

    def test_ambiguous_codon_is_translated_as_unknown(self) -> None:
        # ATG NNN TAA -> NNN cannot be resolved to one amino acid.
        orf = detect_orfs("ATGNNNTAA").orfs[0]

        assert orf.dna_sequence == "ATGNNNTAA"
        assert orf.protein_sequence == "MX"
        assert orf.ambiguous_codon_count == 1
        assert orf.has_ambiguous_bases is True

    def test_ambiguous_codon_can_still_have_a_definite_translation(self) -> None:
        # ATH is always isoleucine (ATT, ATC or ATA).
        orf = detect_orfs("ATGATHTAA").orfs[0]

        assert orf.protein_sequence == "MI"
        assert orf.ambiguous_codon_count == 1

    def test_ambiguous_codon_is_not_a_definite_start(self) -> None:
        # NTG could expand to ATG, but it is not literally ATG.
        assert detect_orfs("NTGAAATAA").count == 0

    def test_ambiguous_codon_is_not_a_definite_stop(self) -> None:
        # ATG AAA TAN AAA TAA: TAN could be a stop but is not definite, so the
        # ORF continues to the real TAA at the end.
        orf = detect_orfs("ATGAAATANAAATAA").orfs[0]

        assert (orf.start, orf.stop) == (0, 15)
        assert orf.protein_sequence == "MKXK"
        assert orf.length == 15

    def test_codon_compatible_only_with_stop_is_reported_as_unknown(self) -> None:
        # TAR expands only to TAA/TAG, both stops, so Biopython would print '*'.
        # The ORF does not end there, so the residue is unknown, not a stop.
        orf = detect_orfs("ATGAAATARCCCTAA").orfs[0]

        assert orf.protein_sequence == "MKXP"
        assert "*" not in orf.protein_sequence

    def test_ambiguous_reverse_orf_is_handled(self) -> None:
        # Reverse complement of ATG NNN TAA is TTA NNN CAT.
        analysis = detect_orfs("TTANNNCAT")

        orf = analysis.orfs[0]
        assert orf.signed_frame == "-1"
        assert orf.dna_sequence == "ATGNNNTAA"
        assert orf.protein_sequence == "MX"

    def test_ambiguous_bases_do_not_resolve_starts_or_stops(self) -> None:
        # NNN in place of the start codon means no ORF can begin.
        analysis = detect_orfs("NNNAAATAA")

        assert analysis.count == 0


class TestNoOrfs:
    """Sequences with no complete ORF return an honest empty result."""

    def test_sequence_without_a_start_codon(self) -> None:
        analysis = detect_orfs("AAACCCGGG")

        assert analysis.count == 0
        assert analysis.has_orfs is False
        assert analysis.orfs == ()
        assert analysis.longest_orf is None

    def test_all_six_frames_are_still_reported(self) -> None:
        analysis = detect_orfs("AAACCCGGG")

        assert [frame.signed_frame for frame in analysis.frames] == [
            "+1",
            "+2",
            "+3",
            "-1",
            "-2",
            "-3",
        ]
        assert all(frame.orfs == () for frame in analysis.frames)

    def test_sequence_shorter_than_one_codon(self) -> None:
        analysis = detect_orfs("AT")

        assert analysis.count == 0
        assert len(analysis.frames) == 6


class TestIncompleteOrfs:
    """A start codon without a stop is counted, never reported as an ORF."""

    SEQUENCE = "AAAATGAAACCC"

    def test_incomplete_start_is_not_an_orf(self) -> None:
        analysis = detect_orfs(self.SEQUENCE)

        assert analysis.count == 0
        assert analysis.incomplete_start_count >= 1

    def test_incomplete_count_is_kept_per_forward_frame(self) -> None:
        analysis = detect_orfs(self.SEQUENCE)
        frame_plus_one = analysis.forward_frames[0]

        assert frame_plus_one.incomplete_start_count == 1
        assert frame_plus_one.orfs == ()


class TestInvalidAndEmptyInput:
    """Invalid input is rejected rather than translated or partially used."""

    @pytest.mark.parametrize("text", ["", "   \n\t "])
    def test_empty_sequence_raises(self, text: str) -> None:
        with pytest.raises(EmptySequenceError):
            detect_orfs(text)

    @pytest.mark.parametrize("sequence", ["ATGXAA", "ATGURA", "ATG-AAA"])
    def test_invalid_letters_raise(self, sequence: str) -> None:
        with pytest.raises(InvalidSequenceError):
            detect_orfs(sequence)

    def test_non_string_raises_type_error(self) -> None:
        with pytest.raises(TypeError):
            detect_orfs(None)  # type: ignore[arg-type]


class TestAnalysisMethods:
    """The summary helpers used by the interface stay consistent."""

    SEQUENCE = "ATGAAATAAGGGATGGCCTTTTAA"

    def test_longest_orf(self) -> None:
        analysis = detect_orfs(self.SEQUENCE)

        assert analysis.longest_orf is not None
        assert analysis.longest_orf.length == 12
        assert analysis.longest_orf.protein_sequence == "MAF"

    def test_orf_identifiers_are_unique(self) -> None:
        analysis = detect_orfs(self.SEQUENCE)
        identifiers = [orf.identifier for orf in analysis.orfs]

        assert len(identifiers) == len(set(identifiers))

    def test_dataframe_uses_one_based_coordinates(self) -> None:
        table = detect_orfs(self.SEQUENCE).to_dataframe()

        assert list(table.columns) == [
            "ORF",
            "Strand",
            "Frame",
            "Start (1-based)",
            "Stop (1-based)",
            "Length (nt)",
            "Protein length (aa)",
            "Protein",
        ]
        assert table.iloc[0]["ORF"] == "ORF+1.1"
        assert table.iloc[0]["Start (1-based)"] == 1
        assert table.iloc[0]["Stop (1-based)"] == 9
        assert table.iloc[0]["Length (nt)"] == 9
        assert table.iloc[0]["Protein"] == "MK"

    def test_empty_dataframe_keeps_its_columns(self) -> None:
        table = detect_orfs("AAACCCGGG").to_dataframe()

        assert len(table) == 0
        assert "Protein" in table.columns

    def test_forward_and_reverse_frame_helpers(self) -> None:
        analysis = detect_orfs("CGCGTTATTTCATATATAT")

        assert [frame.signed_frame for frame in analysis.forward_frames] == [
            "+1",
            "+2",
            "+3",
        ]
        assert [frame.signed_frame for frame in analysis.reverse_frames] == [
            "-1",
            "-2",
            "-3",
        ]
