"""Six-frame open reading frame (ORF) detection.

Why this module exists
----------------------
Phases 3-5 described a DNA sequence: which bases it contains, how GC-rich it
is, and what its partner strand looks like. This module asks what the sequence
*encodes* by finding open reading frames — stretches that begin with a start
codon and run, in frame, to the first stop codon.

All biological rules live here. The Streamlit page only displays the objects
this module returns, so the detection can be tested without a web server and the
interface can never disagree with the analysis.

Biological background
---------------------
A **reading frame** is a fixed way of grouping nucleotides into triplets
(codons). Because a codon is three bases long, the same sequence can be read
three ways on each strand:

* forward strand, frames +1, +2 and +3, starting at nucleotide offsets 0, 1
  and 2;
* reverse strand, frames -1, -2 and -3, starting at offsets 0, 1 and 2 of the
  reverse complement.

The reverse strand is read through its reverse complement because genes can be
transcribed from either strand.

With the standard genetic code (NCBI translation table 1):

* ``ATG`` is the start codon and codes for methionine (M);
* ``TAA``, ``TAG`` and ``TGA`` are the three stop codons;
* every other triplet codes for an amino acid.

An **open reading frame** here is a *complete* ORF: an ``ATG`` followed, in the
same frame, by one of the three stop codons. A start codon with no downstream
in-frame stop is **incomplete** and is not reported as an ORF; the analysis
counts it separately so the interface can say why nothing was found.

Every ``ATG`` is considered on its own. That means two starts inside one
stretch produce two ORFs that share a stop codon — the outer and the nested
inner ORF — and a new ``ATG`` after a stop starts another ORF in the same
frame. Reporting nested ORFs is the honest choice: biology does not guarantee
that the first ``ATG`` is the one a cell uses.

Coordinate conventions
----------------------
Internally every position is **zero-based and half-open**, measured on the
input sequence written 5' to 3' on the forward strand:

``ORF.start``
    Index of the first nucleotide of the start codon.
``ORF.stop``
    One past the last nucleotide of the stop codon.

For a forward ORF, ``dna_sequence == sequence[start:stop]``. For a reverse ORF
the same interval still refers to the *input* sequence, but the ORF is read on
the opposite strand, so its DNA is
``reverse_complement(sequence[start:stop])`` and its 5' end is the nucleotide
at ``stop - 1``. Converting reverse-complement coordinates back to the input
sequence is done once, in ``_scan_reading_frame``, rather than in the interface.

The interface shows biological coordinates, which are **one-based and
inclusive**: ``ORF.start_1based = start + 1`` and ``ORF.stop_1based = stop``.
For example, a forward ORF with internal ``start=3, stop=15`` is shown as
positions 4-15 and is 12 nucleotides long.

Ambiguous nucleotides
---------------------
The input may contain IUPAC ambiguity codes such as N, R or Y (see
``sequence_validator``). They are kept exactly as supplied: this module never
guesses which base is meant. Two consequences matter:

* A start codon must be exactly ``ATG`` and a stop codon exactly ``TAA``,
  ``TAG`` or ``TGA``. A triplet such as ``NTG`` or ``TAR`` is never treated as
  a definite start or stop, even if one possible expansion would be one.
* Translation is delegated to Biopython, which uses a single amino-acid letter
  only when every possible expansion of the codon gives that residue (``GCN``
  always means alanine), and ``X`` when the possibilities disagree. A codon
  like ``TAR`` can only be a stop, so Biopython would print ``*``; because the
  ORF did not actually end there, this module reports that position as ``X``
  (unknown) rather than inventing a stop. The terminal stop codon is always
  removed from the protein, so ``protein_length == length // 3 - 1``.
"""

from dataclasses import dataclass

import pandas as pd
from Bio.Seq import Seq

from .sequence_transformations import reverse_complement_sequence
from .sequence_validator import CANONICAL_BASES, validate_sequence

#: The only start codon used by this implementation.
START_CODON = "ATG"
#: The three stop codons of the standard genetic code.
STOP_CODONS = frozenset({"TAA", "TAG", "TGA"})
#: NCBI translation table 1, the standard genetic code.
GENETIC_CODE_TABLE = 1

FORWARD_STRAND = "+"
REVERSE_STRAND = "-"
READING_FRAME_NUMBERS = (1, 2, 3)

#: Shortest complete ORF: a start codon plus a stop codon, no amino acids
#: between them.
MIN_ORF_NUCLEOTIDES = 6


@dataclass(frozen=True)
class ORF:
    """One complete open reading frame.

    ``start`` and ``stop`` are zero-based, half-open coordinates on the input
    forward sequence. See the module docstring for the full convention.
    ``frame`` is always 1, 2 or 3; the strand carries the sign.
    """

    identifier: str
    dna_sequence: str
    protein_sequence: str
    strand: str
    frame: int
    start: int
    stop: int
    ambiguous_codon_count: int = 0

    @property
    def signed_frame(self) -> str:
        """The frame as displayed, e.g. ``"+2"`` or ``"-3"``."""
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
        """Coordinates in biological notation, e.g. ``"4..15"``."""
        return f"{self.start_1based}..{self.stop_1based}"

    @property
    def has_ambiguous_bases(self) -> bool:
        """True when the ORF contains at least one IUPAC ambiguity code."""
        return any(base not in CANONICAL_BASES for base in self.dna_sequence)


@dataclass(frozen=True)
class ReadingFrame:
    """The ORFs found in one of the six reading frames.

    ``incomplete_start_count`` counts start codons in this frame that had no
    downstream in-frame stop codon. They are not ORFs, but reporting them
    explains why a sequence with visible ``ATG`` codons can yield no results.
    """

    strand: str
    frame: int
    orfs: tuple[ORF, ...]
    incomplete_start_count: int = 0

    @property
    def signed_frame(self) -> str:
        """The frame as displayed, e.g. ``"-2"``."""
        return f"{self.strand}{self.frame}"


@dataclass(frozen=True)
class ORFAnalysis:
    """The result of searching all six reading frames of one sequence.

    ``frames`` always contains six ``ReadingFrame`` objects in the order
    +1, +2, +3, -1, -2, -3, including frames with no ORFs, so the interface can
    show that every frame was searched.
    """

    sequence: str
    frames: tuple[ReadingFrame, ...]

    @property
    def orfs(self) -> tuple[ORF, ...]:
        """Every complete ORF, grouped by frame in the order +1 to -3."""
        return tuple(orf for frame in self.frames for orf in frame.orfs)

    @property
    def count(self) -> int:
        """Number of complete ORFs found."""
        return len(self.orfs)

    @property
    def forward_orfs(self) -> tuple[ORF, ...]:
        """ORFs read on the forward strand."""
        return tuple(orf for orf in self.orfs if orf.strand == FORWARD_STRAND)

    @property
    def reverse_orfs(self) -> tuple[ORF, ...]:
        """ORFs read on the reverse strand."""
        return tuple(orf for orf in self.orfs if orf.strand == REVERSE_STRAND)

    @property
    def forward_frames(self) -> tuple[ReadingFrame, ...]:
        """The three forward reading frames, +1 to +3."""
        return tuple(
            frame for frame in self.frames if frame.strand == FORWARD_STRAND
        )

    @property
    def reverse_frames(self) -> tuple[ReadingFrame, ...]:
        """The three reverse reading frames, -1 to -3."""
        return tuple(
            frame for frame in self.frames if frame.strand == REVERSE_STRAND
        )

    @property
    def has_orfs(self) -> bool:
        """True when at least one complete ORF was found."""
        return self.count > 0

    @property
    def incomplete_start_count(self) -> int:
        """Start codons in all six frames with no downstream stop codon."""
        return sum(frame.incomplete_start_count for frame in self.frames)

    @property
    def longest_orf(self) -> ORF | None:
        """The longest ORF by nucleotide length, or ``None`` if there are none.

        Ties keep the first ORF in +1 to -3 order, so the result is
        deterministic.
        """
        return max(self.orfs, key=lambda orf: orf.length, default=None)

    def to_dataframe(self) -> pd.DataFrame:
        """Return every ORF as one row for display, in +1 to -3 frame order.

        Coordinates are the one-based inclusive values a biologist expects;
        the internal half-open values stay in the ``ORF`` objects. The protein
        column excludes the terminal stop codon.
        """
        return pd.DataFrame(
            [
                {
                    "ORF": orf.identifier,
                    "Strand": orf.strand,
                    "Frame": orf.signed_frame,
                    "Start (1-based)": orf.start_1based,
                    "Stop (1-based)": orf.stop_1based,
                    "Length (nt)": orf.length,
                    "Protein length (aa)": orf.protein_length,
                    "Protein": orf.protein_sequence,
                }
                for orf in self.orfs
            ],
            columns=[
                "ORF",
                "Strand",
                "Frame",
                "Start (1-based)",
                "Stop (1-based)",
                "Length (nt)",
                "Protein length (aa)",
                "Protein",
            ],
        )


def _first_stop_index(frame_sequence: str, search_from: int) -> int | None:
    """Return the index of the first in-frame stop codon at or after a position.

    Only complete codons are considered, and only the three literal stop
    codons count: an ambiguous triplet is not a definite stop. ``None`` means
    the frame has no downstream stop codon.
    """
    for index in range(search_from, len(frame_sequence) - 2, 3):
        if frame_sequence[index : index + 3] in STOP_CODONS:
            return index
    return None


def _translate_orf(orf_dna: str) -> str:
    """Translate a complete ORF, excluding its terminal stop codon.

    Biopython performs the translation with the standard genetic code. The
    final three nucleotides are a definite stop codon by construction, so they
    are trimmed before translating; that keeps the start methionine and makes
    the protein exactly one residue shorter than the codon count.

    An ambiguous codon can make Biopython emit ``*`` (for example ``TAR``,
    which can only expand to a stop). Such a codon did not end the ORF here,
    because only the three definite stop codons do, so its residue is reported
    as ``X`` (unknown) instead of a misleading stop symbol.
    """
    coding_sequence = orf_dna[:-3]
    protein = str(Seq(coding_sequence).translate(table=GENETIC_CODE_TABLE))
    return protein.replace("*", "X")


def _count_ambiguous_codons(orf_dna: str) -> int:
    """Count codons in ``orf_dna`` that contain an IUPAC ambiguity code."""
    return sum(
        1
        for index in range(0, len(orf_dna), 3)
        if any(base not in CANONICAL_BASES for base in orf_dna[index : index + 3])
    )


def _scan_reading_frame(
    frame_sequence: str,
    *,
    offset: int,
    strand: str,
    frame: int,
    input_length: int,
) -> tuple[tuple[ORF, ...], int]:
    """Find every complete ORF in one reading frame.

    ``frame_sequence`` is the forward input for ``"+"`` or its reverse
    complement for ``"-"``. ``offset`` is 0, 1 or 2 and fixes the first codon of
    the frame. Coordinates are translated back to the input sequence here, so
    callers never have to think about reverse-complement indices.

    Every ``ATG`` is evaluated separately, which reports nested and repeated
    ORFs rather than only the longest one. Returns the ORFs and the number of
    start codons that had no downstream stop codon.

    Raises
    ------
    ValueError
        If ``strand``, ``frame`` or ``offset`` is inconsistent.
    """
    if strand not in (FORWARD_STRAND, REVERSE_STRAND):
        raise ValueError(f"strand must be '+' or '-', got {strand!r}")
    if frame not in READING_FRAME_NUMBERS:
        raise ValueError(f"frame must be 1, 2 or 3, got {frame!r}")
    if offset != frame - 1:
        raise ValueError(
            f"frame {frame} must start at codon offset {frame - 1}, got {offset}"
        )

    start_indices = [
        index
        for index in range(offset, len(frame_sequence) - 2, 3)
        if frame_sequence[index : index + 3] == START_CODON
    ]

    orfs = []
    incomplete_start_count = 0
    for ordinal, start_index in enumerate(start_indices, start=1):
        stop_index = _first_stop_index(frame_sequence, start_index + 3)
        if stop_index is None:
            # A start codon without a stop codon is an incomplete ORF. It is
            # counted, never reported as a complete ORF.
            incomplete_start_count += 1
            continue

        orf_dna = frame_sequence[start_index : stop_index + 3]

        if strand == FORWARD_STRAND:
            start, stop = start_index, stop_index + 3
        else:
            # Reverse-complement index k corresponds to input index
            # input_length - 1 - k, so the half-open interval [start, stop)
            # in the reverse complement maps to [input_length - stop,
            # input_length - start) in the input.
            start = input_length - (stop_index + 3)
            stop = input_length - start_index

        orfs.append(
            ORF(
                identifier=f"ORF{strand}{frame}.{ordinal}",
                dna_sequence=orf_dna,
                protein_sequence=_translate_orf(orf_dna),
                strand=strand,
                frame=frame,
                start=start,
                stop=stop,
                ambiguous_codon_count=_count_ambiguous_codons(orf_dna),
            )
        )

    return tuple(orfs), incomplete_start_count


def detect_orfs(sequence: str) -> ORFAnalysis:
    """Search all six reading frames of ``sequence`` for complete ORFs.

    The sequence is cleaned and validated first, so lowercase input, spaces and
    line breaks are accepted exactly as they are everywhere else in SeqSense.

    Parameters
    ----------
    sequence:
        DNA text containing A, C, G, T and optional IUPAC ambiguity codes.

    Returns
    -------
    ORFAnalysis
        Six ``ReadingFrame`` objects (even when empty) and their ORFs.

    Raises
    ------
    EmptySequenceError
        If the sequence is empty after whitespace is removed.
    InvalidSequenceError
        If the sequence contains a character that is not a DNA letter. Invalid
        input is never translated or partially analysed.
    """
    cleaned_sequence = validate_sequence(sequence).sequence

    # The reverse strand is read through Biopython's reverse complement, so the
    # base-pairing rules are not re-implemented here.
    reverse_complement = reverse_complement_sequence(cleaned_sequence)

    frames = []
    for strand, frame_sequence in (
        (FORWARD_STRAND, cleaned_sequence),
        (REVERSE_STRAND, reverse_complement),
    ):
        for frame in READING_FRAME_NUMBERS:
            orfs, incomplete_start_count = _scan_reading_frame(
                frame_sequence,
                offset=frame - 1,
                strand=strand,
                frame=frame,
                input_length=len(cleaned_sequence),
            )
            frames.append(
                ReadingFrame(
                    strand=strand,
                    frame=frame,
                    orfs=orfs,
                    incomplete_start_count=incomplete_start_count,
                )
            )

    return ORFAnalysis(sequence=cleaned_sequence, frames=tuple(frames))


__all__ = [
    "FORWARD_STRAND",
    "GENETIC_CODE_TABLE",
    "MIN_ORF_NUCLEOTIDES",
    "ORF",
    "ORFAnalysis",
    "READING_FRAME_NUMBERS",
    "REVERSE_STRAND",
    "ReadingFrame",
    "START_CODON",
    "STOP_CODONS",
    "detect_orfs",
]
