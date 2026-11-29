"""Cleaning and validation of DNA sequence text.

Why this module exists
----------------------
Sequence text arrives from three places: a FASTA file, a plain TXT file, or a
paste box. All three are messy in different ways — FASTA wraps lines, pastes
carry spaces and newlines, files may mix upper and lower case. This module is
the single place that decides whether text is usable DNA, so every later
analysis can trust its input.

Biological background
---------------------
DNA is written as a string of nucleotides: A (adenine), C (cytosine),
G (guanine) and T (thymine). These four are the *canonical* bases.

Sequencing and database records also use IUPAC ambiguity codes, which mean
"one of several possible bases":

    N = any base      R = A or G      Y = C or T      S = G or C
    W = A or T        K = G or T      M = A or C      B = C, G or T
    D = A, G or T     H = A, C or T   V = A, C or G

An ambiguity code is valid DNA notation, so it is accepted — but it is counted
separately from A/C/G/T, because it does not tell us which base is really
there. Anything outside ACGT plus these codes is rejected and reported. This
module never substitutes one character for another: silently changing a
character would invent sequence data that the user never supplied.
"""

from dataclasses import dataclass

CANONICAL_BASES = frozenset("ACGT")
AMBIGUOUS_BASES = frozenset("NRYSWKMBDHV")
VALID_DNA_LETTERS = CANONICAL_BASES | AMBIGUOUS_BASES

# How many offending letters/positions to list before summarising the rest.
MAX_REPORTED_LETTERS = 5
MAX_REPORTED_POSITIONS = 5


class SequenceValidationError(ValueError):
    """Base class for problems with the sequence text itself.

    It subclasses ValueError, so callers can catch ValueError if they only
    want to know that the input was unusable.
    """


class EmptySequenceError(SequenceValidationError):
    """Raised when nothing is left after whitespace has been removed."""


class InvalidSequenceError(SequenceValidationError):
    """Raised when the sequence contains characters that are not DNA letters.

    Attributes
    ----------
    invalid_letters:
        The distinct offending characters, sorted, for callers that want to
        react to them (for example to highlight them in the interface).
    """

    def __init__(self, message: str, invalid_letters: tuple[str, ...] = ()) -> None:
        super().__init__(message)
        self.invalid_letters = invalid_letters


@dataclass(frozen=True)
class ValidationResult:
    """A cleaned, valid sequence plus a small summary of its alphabet.

    ``sequence`` is always uppercase and free of whitespace.
    ``canonical_count`` counts A/C/G/T; ``ambiguous_count`` counts the IUPAC
    codes. The two add up to ``length``.
    """

    sequence: str
    canonical_count: int
    ambiguous_count: int
    ambiguous_letters: tuple[str, ...]

    @property
    def length(self) -> int:
        """Number of nucleotides (canonical plus ambiguous)."""
        return len(self.sequence)

    @property
    def has_ambiguous_bases(self) -> bool:
        """True when at least one IUPAC ambiguity code is present."""
        return self.ambiguous_count > 0


def clean_sequence_text(raw_text: str) -> str:
    """Remove whitespace and upper-case the text.

    FASTA wraps sequences at fixed widths and pasted text may contain spaces,
    tabs or Windows (CRLF) line endings. None of that is biological
    information, so it is removed. Case is also not information in DNA, so
    ``atg`` and ``ATG`` mean the same thing.

    Raises
    ------
    TypeError
        If ``raw_text`` is not a string (a programming error, not user input).
    EmptySequenceError
        If nothing remains after whitespace is removed.
    """
    if not isinstance(raw_text, str):
        raise TypeError(f"sequence text must be a str, got {type(raw_text).__name__}")

    # str.split() with no arguments splits on any run of whitespace
    # (spaces, tabs, newlines, carriage returns) and drops empty pieces.
    cleaned_sequence = "".join(raw_text.split()).upper()

    if not cleaned_sequence:
        raise EmptySequenceError(
            "The sequence is empty. Provide at least one nucleotide "
            "(A, C, G or T) after removing spaces and line breaks."
        )

    return cleaned_sequence


def _format_invalid_letter_message(
    sequence: str, invalid_letters: tuple[str, ...]
) -> str:
    """Build a message that names each bad character and where it occurs.

    Positions are reported 1-based because that is how biologists and most
    sequence viewers count, and they refer to the cleaned sequence (after
    whitespace removal).
    """
    described_letters = []
    for letter in invalid_letters[:MAX_REPORTED_LETTERS]:
        positions = [index for index, base in enumerate(sequence, start=1) if base == letter]
        shown_positions = ", ".join(str(position) for position in positions[:MAX_REPORTED_POSITIONS])
        if len(positions) > MAX_REPORTED_POSITIONS:
            remaining = len(positions) - MAX_REPORTED_POSITIONS
            shown_positions += f" and {remaining} more"
        described_letters.append(f"'{letter}' at position(s) {shown_positions}")

    message = (
        "Invalid DNA character(s) found: "
        + "; ".join(described_letters)
        + f". Allowed characters are the canonical bases A, C, G, T and the "
        f"IUPAC ambiguity codes {', '.join(sorted(AMBIGUOUS_BASES))}. "
        "Positions are 1-based and count from the first nucleotide after "
        "spaces and line breaks are removed."
    )

    if "U" in invalid_letters:
        message += (
            " The letter 'U' belongs to RNA; SeqSense analyses DNA, where "
            "uracil is written as T."
        )

    return message


def validate_sequence(raw_text: str) -> ValidationResult:
    """Clean the text and confirm every character is a valid DNA letter.

    Returns
    -------
    ValidationResult
        The cleaned sequence with canonical and ambiguous counts.

    Raises
    ------
    EmptySequenceError
        If the text contains no nucleotides.
    InvalidSequenceError
        If any character is neither A/C/G/T nor an IUPAC ambiguity code.
    """
    sequence = clean_sequence_text(raw_text)

    invalid_letters = tuple(sorted({letter for letter in sequence if letter not in VALID_DNA_LETTERS}))
    if invalid_letters:
        raise InvalidSequenceError(
            _format_invalid_letter_message(sequence, invalid_letters),
            invalid_letters=invalid_letters,
        )

    canonical_count = sum(1 for letter in sequence if letter in CANONICAL_BASES)
    ambiguous_letters = tuple(sorted({letter for letter in sequence if letter in AMBIGUOUS_BASES}))

    # Every letter is now known to be canonical or ambiguous, so subtraction
    # is simpler (and cheaper) than a second pass with a counter.
    ambiguous_count = len(sequence) - canonical_count

    return ValidationResult(
        sequence=sequence,
        canonical_count=canonical_count,
        ambiguous_count=ambiguous_count,
        ambiguous_letters=ambiguous_letters,
    )
