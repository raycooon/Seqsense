"""DNA complement and reverse complement generation.

Why this module exists
----------------------
Phase 5 answers a basic structural question about a DNA sequence: *what does
the partner strand look like?* The answer comes in two forms, and they are easy
to confuse:

* the **complement** — the partner strand written in the same left-to-right
  order as the input;
* the **reverse complement** — the partner strand read in the opposite
  direction, which is the standard way to write the other strand of a
  double helix.

Everything biological lives here so the Streamlit page only has to display the
strings it is given.

Biological background
---------------------
The two strands of DNA are held together by base pairing:

    A pairs with T
    T pairs with A
    G pairs with C
    C pairs with G

By convention a DNA strand is written 5' to 3' (five-prime to three-prime).
The partner strand runs in the opposite physical direction, so to write it
5' to 3' as well you reverse it — that reversed partner strand is the reverse
complement. For example::

    original            5'-ATGC-3'
    complement          3'-TACG-5'
    reverse complement  5'-GCAT-3'

Sequencing data also uses IUPAC ambiguity codes, and these pair up too:

    R (A or G)  pairs with  Y (C or T)
    K (G or T)  pairs with  M (A or C)
    B (C/G/T)   pairs with  V (A/C/G)
    D (A/G/T)   pairs with  H (A/C/T)
    S, W and N  are their own complements

Biopython does the work
-----------------------
``Seq.complement()`` and ``Seq.reverse_complement()`` already implement the
pairing rules, including every IUPAC code, so this module deliberately contains
no hand-written letter table. Re-implementing the table would be a second place
to keep correct. The work done here is normalisation — through
``sequence_validator``, so lowercase letters, whitespace and invalid characters
behave exactly as they do everywhere else in SeqSense — and packaging the
results.

Output convention
-----------------
All output is uppercase with no whitespace, matching ``DNASequence.sequence``
and every other SeqSense analysis. Case is not biological information, so
``atgc`` and ``ATGC`` produce the same answer. Ambiguous codes are preserved as
complements; they are never resolved into one specific base, because the input
does not say which base is present.
"""

from dataclasses import dataclass

from Bio.Seq import Seq

from .sequence_validator import validate_sequence


@dataclass(frozen=True)
class SequenceTransformation:
    """The original sequence together with its partner-strand forms.

    All three strings are uppercase and free of whitespace. ``complement``
    keeps the original order; ``reverse_complement`` is the partner strand
    written 5' to 3', i.e. ``complement`` reversed.
    """

    original: str
    complement: str
    reverse_complement: str

    @property
    def length(self) -> int:
        """Number of nucleotides in the sequence."""
        return len(self.original)


def complement_sequence(sequence: str) -> str:
    """Return the complementary strand of ``sequence`` in its original order.

    The text is cleaned and validated first, so lowercase input, spaces and
    line breaks are accepted and the result is always uppercase.

    Raises
    ------
    EmptySequenceError
        If the sequence is empty after removing whitespace.
    InvalidSequenceError
        If the sequence contains a character that is not a DNA letter.
    """
    cleaned_sequence = validate_sequence(sequence).sequence

    # Biopython maps each nucleotide to its partner, including IUPAC codes.
    return str(Seq(cleaned_sequence).complement())


def reverse_complement_sequence(sequence: str) -> str:
    """Return the reverse complement of ``sequence``, written 5' to 3'.

    This is the form used for the other strand of a double helix: the
    complement, read in the opposite direction.

    Raises
    ------
    EmptySequenceError
        If the sequence is empty after removing whitespace.
    InvalidSequenceError
        If the sequence contains a character that is not a DNA letter.
    """
    cleaned_sequence = validate_sequence(sequence).sequence

    return str(Seq(cleaned_sequence).reverse_complement())


def transform_sequence(sequence: str) -> SequenceTransformation:
    """Return the original, complement and reverse complement in one object.

    The sequence is validated once here rather than once per function, so the
    interface can display all three strings from a single call.

    Raises
    ------
    EmptySequenceError
        If the sequence is empty after removing whitespace.
    InvalidSequenceError
        If the sequence contains a character that is not a DNA letter.
    """
    cleaned_sequence = validate_sequence(sequence).sequence
    sequence_object = Seq(cleaned_sequence)

    return SequenceTransformation(
        original=cleaned_sequence,
        complement=str(sequence_object.complement()),
        reverse_complement=str(sequence_object.reverse_complement()),
    )


__all__ = [
    "SequenceTransformation",
    "complement_sequence",
    "reverse_complement_sequence",
    "transform_sequence",
]
