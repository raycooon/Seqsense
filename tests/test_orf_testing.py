"""Tests for the predefined ORF validation cases and their comparison.

The point of these tests is that the validation panel itself can fail. A
comparison that always passes would be worse than no panel, so these tests
include deliberately wrong expectations and check that they produce FAIL.
"""

import pandas as pd
import pytest

from src.orf_analysis import detect_orfs
from src.orf_testing import (
    COMPARED_FIELDS,
    ORFTestCase,
    ORF_TEST_CASES,
    ExpectedORF,
    run_orf_test_cases,
)
from src.sequence_transformations import reverse_complement_sequence


class TestPredefinedCases:
    """The twelve cases exist, are complete and pass the real analysis."""

    def test_twelve_cases_in_the_requested_order(self) -> None:
        assert [case.name for case in ORF_TEST_CASES] == [
            "Basic forward-strand ORF",
            "Reverse-strand ORF",
            "No ORF found",
            "Multiple ORFs",
            "Ambiguous nucleotide sequence",
            "Incomplete ORFs",
            "Reading frame +1",
            "Reading frame +2",
            "Reading frame +3",
            "Reading frame -1",
            "Reading frame -2",
            "Reading frame -3",
        ]

    def test_every_case_runs_and_passes(self) -> None:
        report = run_orf_test_cases()

        assert report.total == 12
        assert report.passed == 12
        assert report.failed == 0
        assert report.pass_percentage == 100.0
        assert report.all_passed is True
        assert all(result.error is None for result in report.results)

    def test_case_sequences_are_clean_uppercase_dna(self) -> None:
        for case in ORF_TEST_CASES:
            assert case.sequence == case.sequence.upper()
            assert case.sequence.strip() == case.sequence
            assert set(case.sequence) <= set("ACGTNRYKMSWBDHV")

    def test_expected_orfs_match_the_input_slice(self) -> None:
        for case in ORF_TEST_CASES:
            for expected in case.expected_orfs:
                input_slice = case.sequence[expected.start : expected.stop]
                if expected.strand == "+":
                    assert input_slice == expected.dna_sequence
                else:
                    assert (
                        reverse_complement_sequence(input_slice)
                        == expected.dna_sequence
                    )


class TestSixReadingFrames:
    """One dedicated sequence per reading frame, with independently known ORFs."""

    @pytest.mark.parametrize(
        ("case_name", "strand", "frame", "start", "stop"),
        [
            ("Reading frame +1", "+", 1, 0, 9),
            ("Reading frame +2", "+", 2, 1, 10),
            ("Reading frame +3", "+", 3, 2, 11),
            ("Reading frame -1", "-", 1, 5, 14),
            ("Reading frame -2", "-", 2, 5, 14),
            ("Reading frame -3", "-", 3, 3, 12),
        ],
    )
    def test_frame_case_has_one_oriented_orf(
        self,
        case_name: str,
        strand: str,
        frame: int,
        start: int,
        stop: int,
    ) -> None:
        case = next(case for case in ORF_TEST_CASES if case.name == case_name)

        assert len(case.expected_orfs) == 1
        expected = case.expected_orfs[0]
        assert (expected.strand, expected.frame) == (strand, frame)
        assert (expected.start, expected.stop) == (start, stop)
        assert expected.dna_sequence == "ATGGCTTAA"
        assert expected.protein_sequence == "MA"
        assert expected.length == 9
        assert expected.protein_length == 2

    @pytest.mark.parametrize(
        ("case_name", "coordinates"),
        [
            ("Reading frame +1", "1..9"),
            ("Reading frame +2", "2..10"),
            ("Reading frame +3", "3..11"),
            ("Reading frame -1", "6..14"),
            ("Reading frame -2", "6..14"),
            ("Reading frame -3", "4..12"),
        ],
    )
    def test_frame_case_display_coordinates(
        self, case_name: str, coordinates: str
    ) -> None:
        case = next(case for case in ORF_TEST_CASES if case.name == case_name)

        assert case.expected_orfs[0].coordinates_text == coordinates

    def test_reverse_frame_coordinates_are_on_the_input_sequence(self) -> None:
        for case_name in (
            "Reading frame -1",
            "Reading frame -2",
            "Reading frame -3",
        ):
            case = next(case for case in ORF_TEST_CASES if case.name == case_name)
            expected = case.expected_orfs[0]
            input_slice = case.sequence[expected.start : expected.stop]

            # The ORF is read 5' to 3' on the reverse strand, but its interval
            # is still an interval on the original input.
            assert reverse_complement_sequence(input_slice) == "ATGGCTTAA"
            assert expected.stop_1based == expected.stop
            assert expected.start_1based == expected.start + 1

    def test_reverse_frame_cases_are_not_the_forward_sequences(self) -> None:
        forward_sequences = {
            next(
                case.sequence
                for case in ORF_TEST_CASES
                if case.name == f"Reading frame +{frame}"
            )
            for frame in (1, 2, 3)
        }
        reverse_sequences = {
            next(
                case.sequence
                for case in ORF_TEST_CASES
                if case.name == f"Reading frame -{frame}"
            )
            for frame in (1, 2, 3)
        }

        assert forward_sequences.isdisjoint(reverse_sequences)


class TestCaseBiology:
    """Spot checks that the expectations describe the requested scenarios."""

    def test_basic_forward_case(self) -> None:
        case = next(
            case
            for case in ORF_TEST_CASES
            if case.name == "Basic forward-strand ORF"
        )
        expected = case.expected_orfs[0]

        assert expected.coordinates_text == "4..12"
        assert expected.dna_sequence == "ATGAAATAA"
        assert expected.protein_sequence == "MK"

    def test_reverse_case_coordinates(self) -> None:
        case = next(
            case for case in ORF_TEST_CASES if case.name == "Reverse-strand ORF"
        )
        expected = case.expected_orfs[0]

        assert expected.coordinates_text == "5..13"
        assert expected.strand == "-"
        assert case.sequence[expected.start : expected.stop] == "TTATTTCAT"

    def test_no_orf_case(self) -> None:
        case = next(
            case for case in ORF_TEST_CASES if case.name == "No ORF found"
        )

        assert case.expected_orfs == ()
        assert case.expected_incomplete_start_count == 0
        assert detect_orfs(case.sequence).count == 0

    def test_multiple_orf_case(self) -> None:
        case = next(
            case for case in ORF_TEST_CASES if case.name == "Multiple ORFs"
        )

        assert [orf.protein_sequence for orf in case.expected_orfs] == ["MK", "MP"]
        assert [orf.coordinates_text for orf in case.expected_orfs] == [
            "1..9",
            "13..21",
        ]

    def test_ambiguous_case_translates_to_unknown(self) -> None:
        case = next(
            case
            for case in ORF_TEST_CASES
            if case.name == "Ambiguous nucleotide sequence"
        )

        assert case.expected_orfs[0].dna_sequence == "ATGAAATARCCCTAA"
        assert case.expected_orfs[0].protein_sequence == "MKXP"
        assert case.expected_orfs[0].coordinates_text == "1..15"

    def test_incomplete_case_expects_only_an_incomplete_start(self) -> None:
        case = next(
            case for case in ORF_TEST_CASES if case.name == "Incomplete ORFs"
        )

        assert case.expected_orfs == ()
        assert case.expected_incomplete_start_count == 1
        assert detect_orfs(case.sequence).incomplete_start_count == 1


class TestComparisonCanFail:
    """A validation panel is only useful if wrong expectations produce FAIL."""

    def test_wrong_protein_produces_a_failed_test(self) -> None:
        base_case = next(
            case
            for case in ORF_TEST_CASES
            if case.name == "Basic forward-strand ORF"
        )
        wrong_orf = ExpectedORF(
            strand="+",
            frame=1,
            start=3,
            stop=12,
            dna_sequence="ATGAAATAA",
            protein_sequence="MX",
        )
        wrong_case = ORFTestCase(
            name="Deliberately wrong protein",
            description="Used to prove that a mismatch is reported.",
            sequence=base_case.sequence,
            expected_orfs=(wrong_orf,),
        )

        report = run_orf_test_cases((wrong_case,))

        assert report.failed == 1
        result = report.results[0]
        assert result.passed is False
        assert result.status == "FAIL"
        failed_fields = [
            comparison.field
            for comparison in result.comparisons
            if not comparison.matches
        ]
        assert failed_fields == ["ORF 1:Protein"]

    def test_missing_orf_produces_mismatched_fields(self) -> None:
        case = ORFTestCase(
            name="Expected an ORF that is not there",
            description="Used to prove that a count mismatch is visible.",
            sequence="AAACCCGGG",
            expected_orfs=(
                ExpectedORF(
                    strand="+",
                    frame=1,
                    start=0,
                    stop=9,
                    dna_sequence="ATGAAATAA",
                    protein_sequence="MK",
                ),
            ),
        )

        result = run_orf_test_cases((case,)).results[0]

        assert result.passed is False
        assert result.expected_count == 1
        assert result.actual_count == 0
        table = result.comparison_dataframe
        assert table.loc[0, "Field"] == "Number of ORFs"
        assert table.loc[0, "Status"] == "FAIL"
        # The ORF is not skipped: each of its fields is compared with
        # "<unexpected>" because the actual result has no ORF at all.
        orf_rows = table[table["ORF"] == "ORF 1"]
        assert len(orf_rows) == len(COMPARED_FIELDS)
        assert set(orf_rows["Status"]) == {"FAIL"}
        assert set(orf_rows["Actual"]) == {"<unexpected>"}

    def test_analysis_error_is_recorded_as_a_failure(self) -> None:
        case = ORFTestCase(
            name="Invalid sequence",
            description="Used to prove that an exception becomes a FAIL.",
            sequence="ATGX",
            expected_orfs=(),
        )

        result = run_orf_test_cases((case,)).results[0]

        assert result.passed is False
        assert result.status == "FAIL"
        assert result.actual_analysis is None
        assert result.error is not None
        assert "InvalidSequenceError" in result.error


class TestReportTables:
    """The dashboard and detail tables use the expected columns."""

    def test_dashboard_table(self) -> None:
        table = run_orf_test_cases().to_dataframe()

        assert list(table.columns) == [
            "#",
            "Test case",
            "Expected ORFs",
            "Actual ORFs",
            "Status",
        ]
        assert len(table) == 12
        assert set(table["Status"]) == {"PASS"}
        assert list(table["#"]) == list(range(1, 13))

    def test_comparison_table_covers_every_requested_field(self) -> None:
        result = run_orf_test_cases().results[0]
        table = result.comparison_dataframe
        fields = set(table["Field"])

        assert "Number of ORFs" in fields
        assert "Incomplete start codons" in fields
        assert set(COMPARED_FIELDS) <= fields
        assert set(table["Status"]) == {"PASS"}

    def test_expected_and_actual_tables_use_one_based_coordinates(self) -> None:
        result = run_orf_test_cases().results[0]
        expected_table = result.expected_dataframe
        actual_table = result.actual_dataframe

        assert isinstance(expected_table, pd.DataFrame)
        assert list(expected_table.columns) == list(actual_table.columns)
        assert expected_table.loc[0, "Start (1-based)"] == 4
        assert expected_table.loc[0, "Stop (1-based)"] == 12
        assert actual_table.loc[0, "Start (1-based)"] == 4
        assert actual_table.loc[0, "Stop (1-based)"] == 12
        assert actual_table.loc[0, "Protein"] == "MK"

    def test_actual_table_for_no_orf_has_columns_but_no_rows(self) -> None:
        case = next(
            case for case in ORF_TEST_CASES if case.name == "No ORF found"
        )
        result = run_orf_test_cases((case,)).results[0]

        assert result.actual_count == 0
        assert len(result.actual_dataframe) == 0
        assert "DNA" in result.actual_dataframe.columns

    def test_actual_table_shows_seqsense_identifiers(self) -> None:
        case = next(
            case for case in ORF_TEST_CASES if case.name == "Multiple ORFs"
        )
        result = run_orf_test_cases((case,)).results[0]

        # The identifier must be the one SeqSense assigned, not a fresh count.
        assert list(result.actual_dataframe["ORF"]) == ["ORF+1.1", "ORF+1.2"]
        assert list(result.actual_dataframe["ORF"]) == [
            orf.identifier for orf in detect_orfs(case.sequence).orfs
        ]

    def test_every_actual_identifier_comes_from_the_analysis(self) -> None:
        report = run_orf_test_cases()

        for result in report.results:
            assert result.actual_analysis is not None
            assert list(result.actual_dataframe["ORF"]) == [
                orf.identifier for orf in result.actual_analysis.orfs
            ]

    def test_comparison_table_shows_identifiers(self) -> None:
        case = next(
            case for case in ORF_TEST_CASES if case.name == "Reading frame -1"
        )
        result = run_orf_test_cases((case,)).results[0]
        table = result.comparison_dataframe

        orf_rows = table[table["Field"].isin(COMPARED_FIELDS)]
        assert set(orf_rows["ORF"]) == {"ORF-1.1"}
        summary_row = table[table["Field"] == "Number of ORFs"]
        assert summary_row["ORF"].item() == "Summary"
