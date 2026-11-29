"""Nucleotide frequency analysis.

Why this module exists
----------------------
Phase 3 answers the first biological question SeqSense can ask about a
sequence: *how many of each nucleotide does it contain, and what percentage of
the sequence is each base?* The module turns one validated sequence into a
structured ``NucleotideAnalysis`` object plus a pandas frequency table. It
contains no Streamlit code, so the numbers can be tested, reused and plotted
independently of the interface.

Biological background
---------------------
A DNA sequence is a string of nucleotides. The four canonical (standard) bases
are:

* **A** — adenine
* **T** — thymine
* **G** — guanine
* **C** — cytosine

Sequencing data and biological databases also use the IUPAC ambiguity codes
(``N`` = any base, ``R`` = A or G, ``Y`` = C or T, and so on). Those letters
are *valid* DNA notation but they are **not** one of the four bases, so they
are counted separately and never folded into the A/T/G/C totals. Doing so
would invent information the data does not contain.

Percentage convention
---------------------
Percentages are calculated against the **full length of the sequence**,
including ambiguous positions::

    percentage(A) = count(A) / length * 100

This is the convention used later for GC content, and it means the four
canonical percentages add up to less than 100 when the sequence contains
ambiguity codes. The remaining share is reported by the ambiguous rows, so
every row of the table adds up to 100 % of the sequence.

Design decisions
----------------
* Counting uses Biopython's ``Seq.count()`` on the cleaned sequence rather
  than ``str.count`` or ``collections.Counter``. Biopython is the project's
  primary biological library and ``Seq.count`` is its own composition
  primitive.
* The input is passed through ``sequence_validator.validate_sequence`` first,
  so lowercase letters and whitespace are handled exactly as they are
  elsewhere in SeqSense, and an invalid character raises an error instead of
  being counted as an "unknown base".
* Results are immutable: a frozen dataclass holding frozen frequency rows. An
  analysis is a snapshot of one sequence and should never be edited in place.
* ``to_dataframe()`` is provided because Phase 8 exports tables to CSV later;
  keeping the table-building here means the interface never has to know how a
  frequency table is assembled.
"""

from dataclasses import dataclass

import pandas as pd
from Bio.Seq import Seq

from .sequence_validator import validate_sequence

#: The four canonical DNA bases, in the order used for tables and charts.
CANONICAL_BASES = ("A", "T", "G", "C")

#: Column names of the frequency table produced by ``to_dataframe()``.
TABLE_COLUMNS = ("Base", "Count", "Percentage (%)", "Type")


@dataclass(frozen=True)
class NucleotideFrequency:
    """One row of a frequency table: a base, its count and its percentage.

    ``is_ambiguous`` is ``True`` for IUPAC ambiguity codes such as ``N`` and
    ``False`` for the four canonical bases. ``percentage`` keeps full floating
    point precision; only ``to_dataframe()`` rounds it for display.
    """

    base: str
    count: int
    percentage: float
    is_ambiguous: bool = False


@dataclass(frozen=True)
class NucleotideAnalysis:
    """The nucleotide composition of one validated DNA sequence.

    ``frequencies`` holds one row per canonical base (always all four, even
    when a count is zero) followed by one row per ambiguity code that actually
    appears, sorted alphabetically.
    """

    sequence: str
    frequencies: tuple[NucleotideFrequency, ...]
    length: int
    canonical_count: int
    ambiguous_count: int

    @property
    def canonical_frequencies(self) -> tuple[NucleotideFrequency, ...]:
        """Rows for A, T, G and C, in that order."""
        return tuple(row for row in self.frequencies if not row.is_ambiguous)

    @property
    def ambiguous_frequencies(self) -> tuple[NucleotideFrequency, ...]:
        """Rows for the ambiguity codes present, sorted alphabetically."""
        return tuple(row for row in self.frequencies if row.is_ambiguous)

    @property
    def ambiguous_letters(self) -> tuple[str, ...]:
        """The ambiguity codes present in the sequence, e.g. ``("N", "R")``."""
        return tuple(row.base for row in self.ambiguous_frequencies)

    @property
    def has_ambiguous_bases(self) -> bool:
        """True when at least one position uses an IUPAC ambiguity code."""
        return self.ambiguous_count > 0

    @property
    def counts(self) -> dict[str, int]:
        """Base-to-count mapping for every row (canonical and ambiguous)."""
        return {row.base: row.count for row in self.frequencies}

    @property
    def percentages(self) -> dict[str, float]:
        """Base-to-percentage mapping for every row (canonical and ambiguous)."""
        return {row.base: row.percentage for row in self.frequencies}

    def count_of(self, base: str) -> int:
        """Return the count for ``base``.

        Raises ``ValueError`` for a letter that is not a DNA letter (for
        example ``"X"``) so a typo cannot silently return 0.
        """
        for row in self.frequencies:
            if row.base == base:
                return row.count
        raise ValueError(
            f"{base!r} is not a base in this analysis. "
            f"Known bases: {', '.join(row.base for row in self.frequencies)}."
        )

    def percentage_of(self, base: str) -> float:
        """Return the percentage for ``base``; same rules as ``count_of``."""
        for row in self.frequencies:
            if row.base == base:
                return row.percentage
        raise ValueError(
            f"{base!r} is not a base in this analysis. "
            f"Known bases: {', '.join(row.base for row in self.frequencies)}."
        )

    def to_dataframe(self) -> pd.DataFrame:
        """Build the frequency table as a pandas DataFrame.

        Columns are ``Base``, ``Count``, ``Percentage (%)`` and ``Type``
        (``"canonical"`` or ``"ambiguous"``). Percentages are rounded to two
        decimal places for display; the exact values stay in the analysis
        object. Because of that rounding the percentages may add up to 99.99
        or 100.01 rather than exactly 100.
        """
        return pd.DataFrame(
            [
                {
                    "Base": row.base,
                    "Count": row.count,
                    "Percentage (%)": round(row.percentage, 2),
                    "Type": "ambiguous" if row.is_ambiguous else "canonical",
                }
                for row in self.frequencies
            ],
            columns=list(TABLE_COLUMNS),
        )


def analyse_nucleotide_frequency(sequence: str) -> NucleotideAnalysis:
    """Count the bases in ``sequence`` and build a ``NucleotideAnalysis``.

    The text is cleaned and checked by ``validate_sequence`` first, so
    lowercase input and line breaks are accepted exactly as they are by the
    loader.

    Raises
    ------
    EmptySequenceError
        If the sequence is empty after removing whitespace.
    InvalidSequenceError
        If the sequence contains a character that is not a DNA letter.

    A note on counting: ambiguity codes are counted on their own. An ``N``
    means "this position is A, C, G or T but we do not know which", so adding
    it to any one base — or splitting it evenly between all four — would
    state something the data does not support. The ``ambiguous_count`` field
    keeps that uncertainty visible.
    """
    validation = validate_sequence(sequence)
    cleaned = validation.sequence

    # Biopython's Seq.count() is the composition primitive: it counts
    # non-overlapping occurrences of a letter without any biology guesswork.
    counted = Seq(cleaned)

    def build_row(base: str, is_ambiguous: bool) -> NucleotideFrequency:
        count = counted.count(base)
        return NucleotideFrequency(
            base=base,
            count=count,
            percentage=count / validation.length * 100,
            is_ambiguous=is_ambiguous,
        )

    canonical_rows = [build_row(base, is_ambiguous=False) for base in CANONICAL_BASES]

    # Only report ambiguity codes that are actually present, so the table does
    # not fill up with rows of zeros for letters like B, D, H, V.
    ambiguous_rows = [
        build_row(letter, is_ambiguous=True)
        for letter in sorted(validation.ambiguous_letters)
    ]

    return NucleotideAnalysis(
        sequence=cleaned,
        frequencies=tuple(canonical_rows + ambiguous_rows),
        length=validation.length,
        canonical_count=validation.canonical_count,
        ambiguous_count=validation.ambiguous_count,
    )


__all__ = [
    "CANONICAL_BASES",
    "TABLE_COLUMNS",
    "NucleotideAnalysis",
    "NucleotideFrequency",
    "analyse_nucleotide_frequency",
]
