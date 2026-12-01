"""Verified test cases for the Phase 6 ORF detection engine.

Why this module exists
----------------------
The ORF analysis in ``orf_analysis`` is only useful if it agrees with biology.
Checking that by hand means reading six reading frames and calculating reverse
coordinates for every sequence, which is slow and easy to get wrong. This module
defines a small, fixed set of **predefined** test cases and compares what
SeqSense reports with results that were verified separately.

It deliberately contains **no ORF detection logic**. Every actual result comes
from calling ``detect_orfs``; this module only holds the expected values, runs
the comparison and reports PASS or FAIL. Keeping the expected values in a
separate module also makes it obvious that a test failure must be fixed in the
analysis code, not in the test by editing a number until it matches.

How the expected values were verified
-------------------------------------
Each sequence was scanned independently, without importing ``orf_analysis``:
the six frames were read by hand-written loops, using Biopython only for the
reverse complement and translation. The six reading-frame sequences were also
checked base by base so that each contains its intended complete ORF. In
particular, every reverse-strand coordinate below is on the **input forward
sequence**, not on the reverse complement.

Coordinate convention
---------------------
``ExpectedORF.start`` and ``ExpectedORF.stop`` use the same zero-based,
half-open convention as ``ORF`` in ``orf_analysis``. The panel displays the
one-based inclusive values, ``start + 1`` and ``stop``, exactly as the normal
analysis section does.
"""

from dataclasses import dataclass

import pandas as pd

from .orf_analysis import FORWARD_STRAND, ORFAnalysis, ORF, REVERSE_STRAND, detect_orfs

#: The fields compared for every ORF, in display order. They cover every
#: result requested for the validation panel.
COMPARED_FIELDS = (
    "Strand",
    "Frame",
    "Start (1-based)",
    "Stop (1-based)",
    "DNA",
    "Protein",
    "DNA length (nt)",
    "Protein length (aa)",
)

#: One row of expected or actual results uses these columns. In the actual
#: table the ``ORF`` column holds the identifier ``detect_orfs`` assigned, such
#: as ``"ORF+1.1"``, exactly as the normal analysis table shows it.
RESULT_COLUMNS = ("ORF",) + COMPARED_FIELDS

#: Status values used in the comparison table.
PASS_STATUS = "PASS"
FAIL_STATUS = "FAIL"


@dataclass(frozen=True)
class ExpectedORF:
    """One ORF that a test sequence must produce.

    ``start`` and ``stop`` are zero-based and half-open on the input sequence,
    matching ``ORF``. The one-based values shown to the reader are derived
    properties, so a test case cannot accidentally store a display coordinate
    in an internal field.
    """

    strand: str
    frame: int
    start: int
    stop: int
    dna_sequence: str
    protein_sequence: str

    def __post_init__(self) -> None:
        if self.strand not in (FORWARD_STRAND, REVERSE_STRAND):
            raise ValueError(f"strand must be '+' or '-', got {self.strand!r}")
        if self.frame not in (1, 2, 3):
            raise ValueError(f"frame must be 1, 2 or 3, got {self.frame!r}")
        if self.start < 0 or self.stop <= self.start:
            raise ValueError(
                f"expected ORF coordinates must satisfy 0 <= start < stop, "
                f"got {self.start}..{self.stop}"
            )
        if len(self.dna_sequence) != self.stop - self.start:
            raise ValueError(
                f"DNA length {len(self.dna_sequence)} does not match coordinates "
                f"{self.start}..{self.stop}"
            )
        if not self.dna_sequence.startswith("ATG"):
            raise ValueError(f"expected ORF must start with ATG: {self.dna_sequence}")
        if self.dna_sequence[-3:] not in {"TAA", "TAG", "TGA"}:
            raise ValueError(
                f"expected ORF must end with a stop codon: {self.dna_sequence}"
            )
        if len(self.dna_sequence) % 3 != 0:
            raise ValueError(
                "expected ORF length must be a multiple of 3: "
                f"{self.dna_sequence}"
            )
        if len(self.protein_sequence) != len(self.dna_sequence) // 3 - 1:
            raise ValueError(
                "protein length must equal DNA length / 3 - 1 for a complete ORF"
            )

    @property
    def signed_frame(self) -> str:
        """The frame as displayed, for example ``"+2"`` or ``"-1"``."""
        return f"{self.strand}{self.frame}"

    @property
    def length(self) -> int:
        """ORF length in nucleotides, including the stop codon."""
        return self.stop - self.start

    @property
    def protein_length(self) -> int:
        """Number of amino acids, excluding the terminal stop codon."""
        return len(self.protein_sequence)

    @property
    def start_1based(self) -> int:
        """First nucleotide of the ORF, one-based and inclusive."""
        return self.start + 1

    @property
    def stop_1based(self) -> int:
        """Last nucleotide of the ORF, one-based and inclusive."""
        return self.stop

    @property
    def coordinates_text(self) -> str:
        """Coordinates in biological notation, for example ``"4..12"``."""
        return f"{self.start_1based}..{self.stop_1based}"

    def to_row(self, ordinal: int) -> dict[str, object]:
        """Return this ORF as one display/comparison row."""
        return {
            "ORF": f"ORF {ordinal}",
            "Strand": self.strand,
            "Frame": self.signed_frame,
            "Start (1-based)": self.start_1based,
            "Stop (1-based)": self.stop_1based,
            "DNA": self.dna_sequence,
            "Protein": self.protein_sequence,
            "DNA length (nt)": self.length,
            "Protein length (aa)": self.protein_length,
        }


def _orf_to_row(orf: ORF) -> dict[str, object]:
    """Return one actual ``ORF`` as a row, keeping SeqSense's identifier.

    The ``ORF`` column uses ``orf.identifier`` (for example ``"ORF-2.1"``) so
    the validation table names each result the same way the normal analysis
    table does, instead of inventing a separate numbering.
    """
    return {
        "ORF": orf.identifier,
        "Strand": orf.strand,
        "Frame": orf.signed_frame,
        "Start (1-based)": orf.start_1based,
        "Stop (1-based)": orf.stop_1based,
        "DNA": orf.dna_sequence,
        "Protein": orf.protein_sequence,
        "DNA length (nt)": orf.length,
        "Protein length (aa)": orf.protein_length,
    }


@dataclass(frozen=True)
class ORFTestCase:
    """One named input sequence and the ORFs it must produce.

    ``expected_incomplete_start_count`` records start codons with no
    downstream in-frame stop. They are never ORFs, but comparing the count
    makes the "Incomplete ORFs" case meaningful: an empty result alone could
    also mean the sequence contained no ``ATG`` at all.
    """

    name: str
    description: str
    sequence: str
    expected_orfs: tuple[ExpectedORF, ...]
    expected_incomplete_start_count: int = 0


@dataclass(frozen=True)
class FieldComparison:
    """One expected value next to the value SeqSense actually produced.

    ``orf_identifier`` is the identifier SeqSense assigned to the ORF this
    comparison belongs to, or ``None`` for summary rows and for ORFs that were
    expected but not produced. It lets the comparison table show the real
    identifier while ``field`` stays a stable key such as ``"ORF 1:Protein"``.
    """

    field: str
    expected: object
    actual: object
    orf_identifier: str | None = None

    @property
    def matches(self) -> bool:
        """True when the expected and actual values are equal."""
        return self.expected == self.actual


@dataclass(frozen=True)
class ORFTestResult:
    """The full comparison for one predefined test case."""

    test_case: ORFTestCase
    actual_analysis: ORFAnalysis | None
    comparisons: tuple[FieldComparison, ...]
    error: str | None = None

    @property
    def expected_count(self) -> int:
        """Number of ORFs the verified test case expects."""
        return len(self.test_case.expected_orfs)

    @property
    def actual_count(self) -> int:
        """Number of ORFs SeqSense actually found."""
        if self.actual_analysis is None:
            return 0
        return self.actual_analysis.count

    @property
    def passed(self) -> bool:
        """True only when the analysis ran and every compared field matches."""
        return (
            self.error is None
            and all(comparison.matches for comparison in self.comparisons)
        )

    @property
    def status(self) -> str:
        """``"PASS"`` or ``"FAIL"`` for display."""
        return PASS_STATUS if self.passed else FAIL_STATUS

    @property
    def expected_dataframe(self) -> pd.DataFrame:
        """The verified expected ORFs as a display table."""
        return pd.DataFrame(
            [
                expected.to_row(ordinal)
                for ordinal, expected in enumerate(
                    self.test_case.expected_orfs, start=1
                )
            ],
            columns=list(RESULT_COLUMNS),
        )

    @property
    def actual_dataframe(self) -> pd.DataFrame:
        """The ORFs SeqSense found, as a display table.

        The ``ORF`` column holds each ORF's own identifier, such as
        ``"ORF+1.1"``, as returned by ``detect_orfs``. The table is empty when
        the analysis failed; the error is shown separately so it is never
        confused with "no ORFs found".
        """
        actual_orfs = () if self.actual_analysis is None else self.actual_analysis.orfs
        return pd.DataFrame(
            [_orf_to_row(orf) for orf in actual_orfs],
            columns=list(RESULT_COLUMNS),
        )

    @property
    def comparison_dataframe(self) -> pd.DataFrame:
        """Every compared field with its expected value, actual value and status.

        The ``ORF`` column shows the identifier SeqSense assigned, so a failed
        row can be traced straight to that ORF. Rows for an ORF that was
        expected but never produced fall back to its expected position, and the
        summary rows are labelled ``"Summary"``.
        """
        rows = []
        for comparison in self.comparisons:
            position_label = (
                comparison.field.split(":", 1)[0]
                if ":" in comparison.field
                else "Summary"
            )
            rows.append(
                {
                    "ORF": comparison.orf_identifier or position_label,
                    "Field": comparison.field.split(":", 1)[-1],
                    # Display values as text so a column can hold counts,
                    # coordinates and sequences without a mixed-type table.
                    "Expected": str(comparison.expected),
                    "Actual": str(comparison.actual),
                    "Status": PASS_STATUS if comparison.matches else FAIL_STATUS,
                }
            )
        return pd.DataFrame(
            rows, columns=["ORF", "Field", "Expected", "Actual", "Status"]
        )


@dataclass(frozen=True)
class ORFTestingReport:
    """The dashboard summary for all predefined test cases."""

    results: tuple[ORFTestResult, ...]

    @property
    def total(self) -> int:
        """Number of predefined tests."""
        return len(self.results)

    @property
    def passed(self) -> int:
        """Number of tests where every comparison matched."""
        return sum(result.passed for result in self.results)

    @property
    def failed(self) -> int:
        """Number of tests with at least one mismatch or an analysis error."""
        return self.total - self.passed

    @property
    def pass_percentage(self) -> float:
        """Share of tests that passed, from 0 to 100."""
        if self.total == 0:
            return 0.0
        return self.passed / self.total * 100

    @property
    def all_passed(self) -> bool:
        """True when every predefined test passed."""
        return self.failed == 0

    def to_dataframe(self) -> pd.DataFrame:
        """Return one dashboard row per test case."""
        return pd.DataFrame(
            [
                {
                    "#": position,
                    "Test case": result.test_case.name,
                    "Expected ORFs": result.expected_count,
                    "Actual ORFs": (
                        "error" if result.error else result.actual_count
                    ),
                    "Status": result.status,
                }
                for position, result in enumerate(self.results, start=1)
            ],
            columns=["#", "Test case", "Expected ORFs", "Actual ORFs", "Status"],
        )


def _compare_orfs(
    expected_orfs: tuple[ExpectedORF, ...],
    actual_orfs: tuple[ORF, ...],
) -> list[FieldComparison]:
    """Compare expected and actual ORFs field by field.

    ORFs are paired by their order in the results, which is deterministic
    (+1 to -3, then by position within a frame). A missing ORF is compared
    against ``"<missing>"`` and an unexpected one against ``"<unexpected>"``,
    so an incorrect count is always visible as failed field rows as well as a
    failed count row.
    """
    comparisons = [
        FieldComparison(
            field="Summary:Number of ORFs",
            expected=len(expected_orfs),
            actual=len(actual_orfs),
        )
    ]

    for ordinal in range(1, max(len(expected_orfs), len(actual_orfs)) + 1):
        expected = (
            expected_orfs[ordinal - 1]
            if ordinal <= len(expected_orfs)
            else None
        )
        actual = actual_orfs[ordinal - 1] if ordinal <= len(actual_orfs) else None
        expected_row = (
            expected.to_row(ordinal)
            if expected is not None
            else {field: "<missing>" for field in COMPARED_FIELDS}
        )
        actual_row = (
            _orf_to_row(actual)
            if actual is not None
            else {field: "<unexpected>" for field in COMPARED_FIELDS}
        )
        identifier = actual.identifier if actual is not None else None
        for field in COMPARED_FIELDS:
            comparisons.append(
                FieldComparison(
                    field=f"ORF {ordinal}:{field}",
                    expected=expected_row[field],
                    actual=actual_row[field],
                    orf_identifier=identifier,
                )
            )

    return comparisons


def run_orf_test_cases(
    test_cases: tuple[ORFTestCase, ...] | None = None,
) -> ORFTestingReport:
    """Run every predefined case through ``detect_orfs`` and compare.

    No detection logic is implemented here: the one call to ``detect_orfs`` is
    the same function the main page uses. An exception from the analysis is
    recorded as a failed test with its message, rather than crashing the
    dashboard and hiding which case broke.

    Parameters
    ----------
    test_cases:
        Cases to run. Defaults to the predefined ``ORF_TEST_CASES``; tests may
        pass a smaller set to check error handling.

    Returns
    -------
    ORFTestingReport
        One ``ORFTestResult`` per case, in the order supplied.
    """
    if test_cases is None:
        test_cases = ORF_TEST_CASES

    results = []
    for test_case in test_cases:
        try:
            actual_analysis = detect_orfs(test_case.sequence)
        except Exception as error:  # recorded as a visible failure, not hidden
            results.append(
                ORFTestResult(
                    test_case=test_case,
                    actual_analysis=None,
                    comparisons=(
                        FieldComparison(
                            field="Summary:Number of ORFs",
                            expected=len(test_case.expected_orfs),
                            actual="analysis error",
                        ),
                    ),
                    error=f"{type(error).__name__}: {error}",
                )
            )
            continue

        comparisons = _compare_orfs(
            test_case.expected_orfs, actual_analysis.orfs
        )
        comparisons.append(
            FieldComparison(
                field="Summary:Incomplete start codons",
                expected=test_case.expected_incomplete_start_count,
                actual=actual_analysis.incomplete_start_count,
            )
        )
        results.append(
            ORFTestResult(
                test_case=test_case,
                actual_analysis=actual_analysis,
                comparisons=tuple(comparisons),
            )
        )

    return ORFTestingReport(results=tuple(results))


#: The twelve predefined cases, in the order requested for the panel.
ORF_TEST_CASES = (
    ORFTestCase(
        name="Basic forward-strand ORF",
        description=(
            "Three padding bases, then ATG AAA TAA in frame +1. The completed "
            "ORF is at one-based positions 4..12 and translates to MK."
        ),
        sequence="AAAATGAAATAACCC",
        expected_orfs=(
            ExpectedORF(
                strand="+",
                frame=1,
                start=3,
                stop=12,
                dna_sequence="ATGAAATAA",
                protein_sequence="MK",
            ),
        ),
    ),
    ORFTestCase(
        name="Reverse-strand ORF",
        description=(
            "The reverse complement contains ATG AAA TAA. Its coordinates are "
            "reported on the input sequence: one-based 5..13, not positions on "
            "the reverse complement."
        ),
        sequence="CGCGTTATTTCATATATAT",
        expected_orfs=(
            ExpectedORF(
                strand="-",
                frame=1,
                start=4,
                stop=13,
                dna_sequence="ATGAAATAA",
                protein_sequence="MK",
            ),
        ),
    ),
    ORFTestCase(
        name="No ORF found",
        description=(
            "AAACCCGGG contains no ATG in any of the six frames, so there is no "
            "complete ORF and no incomplete start codon either."
        ),
        sequence="AAACCCGGG",
        expected_orfs=(),
    ),
    ORFTestCase(
        name="Multiple ORFs",
        description=(
            "Two separate ORFs in frame +1: ATG AAA TAA at 1..9 (MK) and "
            "ATG CCC TAG at 13..21 (MP). The GGG between them is outside both."
        ),
        sequence="ATGAAATAAGGGATGCCCTAG",
        expected_orfs=(
            ExpectedORF(
                strand="+",
                frame=1,
                start=0,
                stop=9,
                dna_sequence="ATGAAATAA",
                protein_sequence="MK",
            ),
            ExpectedORF(
                strand="+",
                frame=1,
                start=12,
                stop=21,
                dna_sequence="ATGCCCTAG",
                protein_sequence="MP",
            ),
        ),
    ),
    ORFTestCase(
        name="Ambiguous nucleotide sequence",
        description=(
            "The R in ATG AAA TAR CCC TAA is an IUPAC purine code (A or G). "
            "TAR is not a definite stop codon, so the ORF continues to the "
            "literal TAA. The ambiguous codon translates to X: MKXP."
        ),
        sequence="ATGAAATARCCCTAA",
        expected_orfs=(
            ExpectedORF(
                strand="+",
                frame=1,
                start=0,
                stop=15,
                dna_sequence="ATGAAATARCCCTAA",
                protein_sequence="MKXP",
            ),
        ),
    ),
    ORFTestCase(
        name="Incomplete ORFs",
        description=(
            "ATG AAA CCC GGG has a start codon but no downstream in-frame stop "
            "codon. It is counted as incomplete and must not be reported as a "
            "complete ORF."
        ),
        sequence="ATGAAACCCGGG",
        expected_orfs=(),
        expected_incomplete_start_count=1,
    ),
    ORFTestCase(
        name="Reading frame +1",
        description=(
            "ATG GCT TAA starts at the first input base, so it is read in "
            "frame +1. It completes at one-based 1..9 and translates to MA."
        ),
        sequence="ATGGCTTAAGGGCCC",
        expected_orfs=(
            ExpectedORF(
                strand="+",
                frame=1,
                start=0,
                stop=9,
                dna_sequence="ATGGCTTAA",
                protein_sequence="MA",
            ),
        ),
    ),
    ORFTestCase(
        name="Reading frame +2",
        description=(
            "One padding base (C), then ATG GCT TAA. The start is at input "
            "position 2, so the completed ORF is in frame +2 at 2..10 and "
            "translates to MA."
        ),
        sequence="CATGGCTTAAGGGCC",
        expected_orfs=(
            ExpectedORF(
                strand="+",
                frame=2,
                start=1,
                stop=10,
                dna_sequence="ATGGCTTAA",
                protein_sequence="MA",
            ),
        ),
        expected_incomplete_start_count=1,
    ),
    ORFTestCase(
        name="Reading frame +3",
        description=(
            "Two padding bases (CC), then ATG GCT TAA. The start is at input "
            "position 3, so the completed ORF is in frame +3 at 3..11 and "
            "translates to MA."
        ),
        sequence="CCATGGCTTAAGGG",
        expected_orfs=(
            ExpectedORF(
                strand="+",
                frame=3,
                start=2,
                stop=11,
                dna_sequence="ATGGCTTAA",
                protein_sequence="MA",
            ),
        ),
        expected_incomplete_start_count=1,
    ),
    ORFTestCase(
        name="Reading frame -1",
        description=(
            "The reverse complement begins ATG GCT TAA, so the ORF is in frame "
            "-1. Its input coordinates are 6..14, because the reverse-complement "
            "start maps back to the other end of the input."
        ),
        sequence="GGCCCTTAAGCCAT",
        expected_orfs=(
            ExpectedORF(
                strand="-",
                frame=1,
                start=5,
                stop=14,
                dna_sequence="ATGGCTTAA",
                protein_sequence="MA",
            ),
        ),
    ),
    ORFTestCase(
        name="Reading frame -2",
        description=(
            "The reverse complement is C ATG GCT TAA GGC C, placing the ORF at "
            "reverse-complement offset 1 and therefore in frame -2. On the "
            "input it occupies one-based 6..14."
        ),
        sequence="GGCCCTTAAGCCATG",
        expected_orfs=(
            ExpectedORF(
                strand="-",
                frame=2,
                start=5,
                stop=14,
                dna_sequence="ATGGCTTAA",
                protein_sequence="MA",
            ),
        ),
        expected_incomplete_start_count=1,
    ),
    ORFTestCase(
        name="Reading frame -3",
        description=(
            "The reverse complement is CC ATG GCT TAA GGG, placing the ORF at "
            "reverse-complement offset 2 and therefore in frame -3. On the "
            "input it occupies one-based 4..12."
        ),
        sequence="CCCTTAAGCCATGG",
        expected_orfs=(
            ExpectedORF(
                strand="-",
                frame=3,
                start=3,
                stop=12,
                dna_sequence="ATGGCTTAA",
                protein_sequence="MA",
            ),
        ),
        expected_incomplete_start_count=1,
    ),
)


__all__ = [
    "COMPARED_FIELDS",
    "ExpectedORF",
    "FieldComparison",
    "ORFTestCase",
    "ORFTestResult",
    "ORFTestingReport",
    "ORF_TEST_CASES",
    "run_orf_test_cases",
]
