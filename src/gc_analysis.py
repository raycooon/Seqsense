"""Overall and sliding-window GC content analysis.

Why this module exists
----------------------
GC content is the share of a DNA sequence made of guanine (G) and cytosine (C).
It is one of the first statistics biologists look at: it hints at how stable a
double helix is (G-C pairs hold three hydrogen bonds, A-T pairs only two), it
differs systematically between genomes and between regions of one genome, and a
sudden change along a sequence can mark a boundary such as a horizontally
transferred island.

This module answers two questions:

* **Overall GC** — what percentage of the sequence is G or C?
* **GC profile** — how does that percentage change when the sequence is scanned
  left to right in overlapping windows? A sliding window turns one number into
  a picture of local composition.

No Streamlit code lives here: the numbers are computed once and can be tested,
reused and plotted independently of the interface.

Biological background
---------------------
The four canonical bases are A (adenine), T (thymine), G (guanine) and
C (cytosine). In double-stranded DNA, G pairs with C and A pairs with T, so the
GC percentage of one strand equals the GC percentage of its reverse complement.

Sequencing also produces IUPAC ambiguity codes such as ``N`` (any base), ``R``
(A or G) and ``Y`` (C or T). These are valid DNA notation but they do not name
a single base.

Percentage convention (this differs from Phase 3, on purpose)
-------------------------------------------------------------
Here the denominator is the number of **canonical** bases, not the full
sequence length::

    GC (%) = (G + C) / (A + T + G + C) * 100

Phase 3 reports each base as a share of the *full* sequence, because there the
question is "what is this sequence made of?" and ambiguity codes are part of
the sequence. GC content asks a narrower question — "of the positions whose
base we actually know, how many are G or C?" — so positions that cannot be
called are left out of the denominator. A ``25``-nt sequence with 5 ``N``
positions therefore reports GC over its 20 canonical positions.

Because the two phases use different denominators their percentages are not
interchangeable, and the printed numbers can differ for sequences that contain
ambiguity codes.

Undefined, not zero
-------------------
If a sequence or a window contains no canonical bases at all (an empty
sequence, or one made only of ``N``), then ``0 / 0`` has no value. Reporting
"0 % GC" would claim the region is AT-rich, which the data does not say. The
analysis returns ``None`` for those cases and the interface shows them as gaps.

Biopython's role
----------------
``Bio.SeqUtils.gc_fraction`` is the calculation primitive. Its default
``ambiguous="remove"`` still treats ``S`` as a GC base and ``W`` as an AT base,
because ``S`` means "G or C" (always GC) and ``W`` means "A or T" (never GC).
That is a defensible convention, but it is not SeqSense's: Phase 3 fixed the
rule that every letter outside A/C/G/T is an ambiguity code and is never folded
into a canonical total. To keep one convention across the project, each window
is reduced to its canonical letters before ``gc_fraction`` is called. The
module also avoids the old ``Bio.SeqUtils.GC`` helper, which no longer exists
in Biopython 1.88.

Window positions
----------------
Window coordinates are **0-based and end-exclusive**, matching Python slicing
and Biopython's coordinate style. For a window ``start=0, end=20``:

* ``start`` is the index of the first nucleotide in the window (0-based),
* ``end`` is one past the last nucleotide, so the window covers ``start`` to
  ``end - 1``,
* the length is ``end - start``,
* in 1-based biological notation the same window is "positions 1 to 20".

Only full-length windows are reported. The trailing fragment at the end of a
sequence is dropped rather than silently reported as a shorter window, so every
window in a profile has the same size and percentages stay comparable. Windows
may overlap (``step < window``), be adjacent (``step == window``), or leave
gaps (``step > window``); the step size decides which.
"""

from dataclasses import dataclass

import pandas as pd
from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction

from .sequence_validator import validate_sequence

#: The four canonical DNA bases, in the same order used by Phase 3.
CANONICAL_BASES = ("A", "T", "G", "C")

#: Column names of the sliding-window table produced by ``to_dataframe()``.
WINDOW_COLUMNS = ("Window", "Start", "End", "GC bases", "Canonical bases", "GC (%)")


@dataclass(frozen=True)
class GCWindow:
    """GC content of one window of a sequence.

    ``start`` and ``end`` are 0-based, end-exclusive coordinates (see the
    module docstring). ``gc_percentage`` is ``None`` when the window holds no
    canonical bases, because GC content is undefined for such a window.
    """

    start: int
    end: int
    gc_count: int
    canonical_count: int
    gc_percentage: float | None

    @property
    def length(self) -> int:
        """Number of nucleotides in the window, including ambiguous ones."""
        return self.end - self.start

    @property
    def is_defined(self) -> bool:
        """True when the window contains at least one canonical base."""
        return self.gc_percentage is not None


@dataclass(frozen=True)
class GCAnalysis:
    """GC content of one validated sequence, plus optional window results.

    ``windows`` is empty unless ``window_size`` and ``step_size`` were given.
    ``gc_percentage`` and ``window_size``/``step_size`` are ``None`` when they
    do not apply (no canonical bases, or no window analysis requested).
    """

    sequence: str
    length: int
    gc_count: int
    canonical_count: int
    ambiguous_count: int
    gc_percentage: float | None
    windows: tuple[GCWindow, ...] = ()
    window_size: int | None = None
    step_size: int | None = None

    @property
    def at_count(self) -> int:
        """Number of canonical bases that are not G or C."""
        return self.canonical_count - self.gc_count

    @property
    def is_defined(self) -> bool:
        """True when the overall GC percentage could be calculated."""
        return self.gc_percentage is not None

    @property
    def undefined_windows(self) -> tuple[GCWindow, ...]:
        """Windows that contain no canonical bases (GC is undefined for them)."""
        return tuple(window for window in self.windows if not window.is_defined)

    def to_dataframe(self) -> pd.DataFrame:
        """Build the sliding-window table as a pandas DataFrame.

        Columns are ``Window`` (1-based row number for humans), ``Start`` and
        ``End`` (0-based, end-exclusive coordinates), ``GC bases``,
        ``Canonical bases`` and ``GC (%)``. Percentages are rounded to two
        decimals for display; the analysis object keeps the exact values.
        Undefined windows keep ``None`` so they are visibly empty instead of
        showing a misleading 0.
        """
        return pd.DataFrame(
            [
                {
                    "Window": number,
                    "Start": window.start,
                    "End": window.end,
                    "GC bases": window.gc_count,
                    "Canonical bases": window.canonical_count,
                    "GC (%)": (
                        None
                        if window.gc_percentage is None
                        else round(window.gc_percentage, 2)
                    ),
                }
                for number, window in enumerate(self.windows, start=1)
            ],
            columns=list(WINDOW_COLUMNS),
        )


def _measure_gc(fragment: str) -> tuple[int, int, float | None]:
    """Return ``(gc_count, canonical_count, gc_percentage)`` for a fragment.

    The fragment is reduced to its canonical letters first, which is what makes
    ``gc_fraction`` follow SeqSense's ambiguity rule (see the module
    docstring). Returns ``None`` as the percentage when no canonical base is
    left, instead of dividing by zero.
    """
    canonical_fragment = "".join(base for base in fragment if base in CANONICAL_BASES)
    if not canonical_fragment:
        return 0, 0, None

    canonical_sequence = Seq(canonical_fragment)
    gc_count = canonical_sequence.count("G") + canonical_sequence.count("C")

    # gc_fraction returns a fraction between 0 and 1, so scale it to percent.
    # With only A/C/G/T in the fragment its denominator is exactly the number
    # of canonical bases.
    percentage = gc_fraction(canonical_sequence) * 100
    return gc_count, len(canonical_fragment), percentage


def _validated_window_parameters(
    sequence: str, window_size: int | None, step_size: int | None
) -> tuple[int, int]:
    """Check the window settings and return them as a pair of integers.

    Raises
    ------
    ValueError
        If only one of the two sizes is given, if either is smaller than 1, or
        if the window is longer than the sequence.
    TypeError
        If a size is not an integer (``True``/``False`` are rejected too,
        because a boolean is not a meaningful window size).
    """
    if window_size is None or step_size is None:
        raise ValueError(
            "window_size and step_size must be given together: "
            f"got window_size={window_size!r}, step_size={step_size!r}."
        )

    for name, value in (("window_size", window_size), ("step_size", step_size)):
        if isinstance(value, bool) or not isinstance(value, int):
            raise TypeError(f"{name} must be an integer, got {type(value).__name__}.")
        if value < 1:
            raise ValueError(f"{name} must be at least 1, got {value}.")

    if window_size > len(sequence):
        raise ValueError(
            f"window_size ({window_size}) is larger than the sequence "
            f"({len(sequence)} nt). Choose a window that fits inside the sequence."
        )

    return window_size, step_size


def _build_windows(sequence: str, window_size: int, step_size: int) -> tuple[GCWindow, ...]:
    """Slide a window across ``sequence`` and measure each full window.

    ``range`` stops before the first start whose window would run past the end
    of the sequence, so the last partial window is never included.
    """
    windows = []
    for start in range(0, len(sequence) - window_size + 1, step_size):
        end = start + window_size
        gc_count, canonical_count, percentage = _measure_gc(sequence[start:end])
        windows.append(
            GCWindow(
                start=start,
                end=end,
                gc_count=gc_count,
                canonical_count=canonical_count,
                gc_percentage=percentage,
            )
        )
    return tuple(windows)


def analyse_gc_content(
    sequence: str,
    *,
    window_size: int | None = None,
    step_size: int | None = None,
) -> GCAnalysis:
    """Calculate overall GC content and, optionally, a sliding-window profile.

    Parameters
    ----------
    sequence:
        DNA text. It is cleaned and validated by Phase 2's
        ``validate_sequence``, so lowercase letters and line breaks are fine.
    window_size:
        Number of nucleotides per window. Give it together with ``step_size``
        to build a profile; leave both out for overall GC only.
    step_size:
        Number of nucleotides between consecutive window starts. A step equal
        to the window size gives non-overlapping windows; a smaller step gives
        overlapping ones.

    Raises
    ------
    EmptySequenceError
        If the sequence contains no nucleotides. This is reported rather than
        treated as "0 % GC", because an empty input is a different statement
        from a measured zero.
    InvalidSequenceError
        If a character is not in the IUPAC DNA alphabet.
    ValueError
        If the window settings are incomplete, smaller than 1, or longer than
        the sequence.
    TypeError
        If a window setting is not an integer.
    """
    validation = validate_sequence(sequence)
    cleaned = validation.sequence

    gc_count, canonical_count, gc_percentage = _measure_gc(cleaned)

    windows: tuple[GCWindow, ...] = ()
    if window_size is not None or step_size is not None:
        window_size, step_size = _validated_window_parameters(
            cleaned, window_size, step_size
        )
        windows = _build_windows(cleaned, window_size, step_size)
    else:
        window_size = step_size = None

    return GCAnalysis(
        sequence=cleaned,
        length=validation.length,
        gc_count=gc_count,
        canonical_count=canonical_count,
        ambiguous_count=validation.ambiguous_count,
        gc_percentage=gc_percentage,
        windows=windows,
        window_size=window_size,
        step_size=step_size,
    )


__all__ = [
    "CANONICAL_BASES",
    "WINDOW_COLUMNS",
    "GCAnalysis",
    "GCWindow",
    "analyse_gc_content",
]
