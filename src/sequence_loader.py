"""Loading DNA sequences from FASTA files, TXT files and pasted text.

Why this module exists
----------------------
Streamlit hands the application raw bytes (uploaded file) or a raw string
(pasted text). This module turns either into a single, validated
``DNASequence`` object. It owns file format concerns (extension, decoding,
record identifiers) and delegates the biological checks to
``sequence_validator``.

Design decisions
----------------
* FASTA is parsed with Biopython's ``SeqIO`` rather than with hand-written
  text splitting. ``SeqIO`` handles multi-line sequences, blank lines and
  record headers correctly.
* A multi-record FASTA file is read as a **list of records**, so the interface
  can let the reader choose which sequence to analyse. The older
  single-sequence helpers still reject multiple records instead of quietly
  using the first one, because silently discarding records would hide part of
  the user's data.
* TXT files may contain either a bare sequence or FASTA text. If the first
  non-blank line starts with ``>`` it is treated as FASTA, so a FASTA file
  saved with a ``.txt`` extension still works.
* Coordinates and record identifiers are reported exactly as written;
  cleaning only removes whitespace and changes case (see ``sequence_validator``).
"""

import warnings
from dataclasses import dataclass
from io import StringIO
from pathlib import Path

from Bio import BiopythonWarning, SeqIO

from .sequence_validator import SequenceValidationError, validate_sequence

FASTA_EXTENSIONS = frozenset({".fasta", ".fa", ".fna", ".fas"})
TXT_EXTENSIONS = frozenset({".txt"})
SUPPORTED_EXTENSIONS = FASTA_EXTENSIONS | TXT_EXTENSIONS


class SequenceLoadingError(ValueError):
    """Base class for problems reading a sequence from a file or text."""


class UnsupportedFileFormatError(SequenceLoadingError):
    """Raised for a file extension SeqSense cannot read."""


class EmptyFileError(SequenceLoadingError):
    """Raised when a file contains no text at all."""


class MalformedFastaError(SequenceLoadingError):
    """Raised when FASTA text cannot be read as a FASTA record."""


class MultipleFastaRecordsError(SequenceLoadingError):
    """Raised when a FASTA file holds more than one record."""


@dataclass(frozen=True)
class DNASequence:
    """One validated DNA sequence and its provenance.

    ``sequence`` is uppercase and contains no whitespace. ``source_format`` is
    one of ``"fasta"``, ``"txt"`` or ``"pasted"`` so the interface can show
    where the sequence came from.
    """

    identifier: str
    description: str
    sequence: str
    source_format: str

    @property
    def length(self) -> int:
        """Number of nucleotides in the cleaned sequence."""
        return len(self.sequence)


def _decode_file_bytes(data: bytes, filename: str) -> str:
    """Decode uploaded bytes as UTF-8 text.

    ``utf-8-sig`` also removes a byte-order mark, which some Windows editors
    add to the start of a file. A decode failure is reported with the filename
    instead of producing garbled characters.
    """
    try:
        return data.decode("utf-8-sig")
    except UnicodeDecodeError as error:
        raise SequenceLoadingError(
            f"{filename} could not be decoded as UTF-8 text. "
            "Save the file as plain UTF-8 and try again."
        ) from error


def _looks_like_fasta(content: str) -> bool:
    """True when the first non-blank line starts with a FASTA '>' header."""
    for line in content.splitlines():
        if line.strip():
            return line.lstrip().startswith(">")
    return False


def parse_fasta_records(content: str) -> tuple[DNASequence, ...]:
    """Parse every FASTA record in ``content`` and validate each sequence.

    Records keep their file order, identifiers and descriptions, so the
    interface can offer a choice without renaming anything. Each record is
    validated independently; one bad record raises instead of being skipped.

    Raises
    ------
    MalformedFastaError
        If no record is found, a header has no identifier, or Biopython
        reports a parsing problem.
    EmptySequenceError / InvalidSequenceError
        If a record's sequence is empty or contains invalid letters.
    """
    # Biopython's "fasta" parser rejects blank lines before the first header,
    # even though such files are common. Leading whitespace carries no
    # biological meaning, so drop it before handing the text to Biopython.
    content_without_leading_blanks = content.lstrip("\r\n\t ")

    # Biopython warns (rather than raising) about several kinds of malformed
    # FASTA input. We capture those warnings so the user gets an error instead
    # of a quietly incomplete sequence.
    try:
        with warnings.catch_warnings(record=True) as caught_warnings:
            warnings.simplefilter("always")
            records = list(SeqIO.parse(StringIO(content_without_leading_blanks), "fasta"))
    except ValueError as error:
        # Raised for text before the first '>' header, among other format
        # problems. Turn Biopython's long explanation into a short message.
        first_line = str(error).splitlines()[0]
        raise MalformedFastaError(
            "Could not read the input as FASTA. A FASTA file must start with a "
            "'>' header line, for example '>my_sequence description' followed "
            f"by the sequence. (Biopython: {first_line})"
        ) from error

    parser_problems = [
        str(warning.message)
        for warning in caught_warnings
        if issubclass(warning.category, BiopythonWarning)
    ]
    if parser_problems:
        raise MalformedFastaError(
            "Biopython could not read the FASTA input cleanly: "
            + " ".join(parser_problems)
        )

    if not records:
        raise MalformedFastaError(
            "No FASTA records found. A FASTA file needs a header line starting "
            "with '>' (for example '>my_sequence my description'), followed by "
            "the sequence itself."
        )

    parsed_records = []
    for record in records:
        # Biopython accepts a bare ">" header and gives the record an empty id.
        # An unnamed record cannot be told apart in a record selector, so it is
        # treated as malformed.
        identifier = record.id.strip()
        if not identifier:
            raise MalformedFastaError(
                "The FASTA header line has no identifier. Write an identifier "
                "immediately after '>', for example '>my_sequence my description'."
            )

        result = validate_sequence(str(record.seq))
        parsed_records.append(
            DNASequence(
                identifier=identifier,
                description=record.description,
                sequence=result.sequence,
                source_format="fasta",
            )
        )

    return tuple(parsed_records)


def parse_fasta_text(content: str) -> DNASequence:
    """Parse exactly one FASTA record and validate its sequence.

    Raises
    ------
    MalformedFastaError
        If no record is found, or Biopython reports a parsing problem.
    MultipleFastaRecordsError
        If the text contains more than one record.
    EmptySequenceError / InvalidSequenceError
        If the record's sequence is empty or contains invalid letters.
    """
    records = parse_fasta_records(content)

    if len(records) > 1:
        raise MultipleFastaRecordsError(
            f"Found {len(records)} FASTA records, but SeqSense analyses one "
            "sequence at a time. Keep the record you need or split the file "
            "into separate FASTA files."
        )

    return records[0]


def load_sequences_from_file_bytes(
    data: bytes, filename: str
) -> tuple[DNASequence, ...]:
    """Load every sequence from uploaded file bytes using the file extension.

    ``filename`` matters: it selects FASTA or TXT parsing and, for plain text
    files, becomes the sequence identifier (``my_sequence.txt`` -> ``my_sequence``).
    A FASTA file may contain several records; a plain TXT file is one sequence.
    """
    suffix = Path(filename).suffix.lower()

    if suffix not in SUPPORTED_EXTENSIONS:
        supported = ", ".join(sorted(SUPPORTED_EXTENSIONS))
        raise UnsupportedFileFormatError(
            f"'{suffix or filename}' is not a supported file type. "
            f"Supported extensions: {supported}."
        )

    content = _decode_file_bytes(data, filename)

    if not content.strip():
        raise EmptyFileError(
            f"{filename} is empty. Upload a file that contains a DNA sequence."
        )

    if suffix in FASTA_EXTENSIONS or _looks_like_fasta(content):
        return parse_fasta_records(content)

    # Plain TXT: treat the whole file as one sequence.
    result = validate_sequence(content)
    return (
        DNASequence(
            identifier=Path(filename).stem or "uploaded_sequence",
            description=f"Plain text sequence from {filename}",
            sequence=result.sequence,
            source_format="txt",
        ),
    )


def load_sequence_from_file_bytes(data: bytes, filename: str) -> DNASequence:
    """Load exactly one sequence from uploaded file bytes.

    Raises ``MultipleFastaRecordsError`` for a multi-record FASTA file; use
    :func:`load_sequences_from_file_bytes` when the reader may choose a record.
    """
    sequences = load_sequences_from_file_bytes(data, filename)

    if len(sequences) > 1:
        raise MultipleFastaRecordsError(
            f"Found {len(sequences)} FASTA records, but SeqSense analyses one "
            "sequence at a time. Keep the record you need or split the file "
            "into separate FASTA files."
        )

    return sequences[0]


def load_sequence_from_path(path: str | Path) -> DNASequence:
    """Load a sequence from a file on disk (handy for scripts and tests)."""
    file_path = Path(path)

    try:
        data = file_path.read_bytes()
    except FileNotFoundError as error:
        raise SequenceLoadingError(f"File not found: {file_path}") from error
    except OSError as error:
        raise SequenceLoadingError(f"Could not read {file_path}: {error}") from error

    return load_sequence_from_file_bytes(data, file_path.name)


def load_pasted_sequences(
    text: str, identifier: str = "pasted_sequence"
) -> tuple[DNASequence, ...]:
    """Load every sequence typed or pasted by the user.

    FASTA text pasted into the box keeps its record identifiers and
    descriptions, including several records. Bare sequence text becomes one
    record using ``identifier`` (ignored for FASTA input).
    """
    if _looks_like_fasta(text):
        return parse_fasta_records(text)

    result = validate_sequence(text)
    return (
        DNASequence(
            identifier=identifier,
            description="Sequence pasted into SeqSense",
            sequence=result.sequence,
            source_format="pasted",
        ),
    )


def load_pasted_sequence(text: str, identifier: str = "pasted_sequence") -> DNASequence:
    """Load exactly one sequence typed or pasted by the user.

    Raises ``MultipleFastaRecordsError`` for multi-record FASTA text; use
    :func:`load_pasted_sequences` when the reader may choose a record.
    """
    sequences = load_pasted_sequences(text, identifier)

    if len(sequences) > 1:
        raise MultipleFastaRecordsError(
            f"Found {len(sequences)} FASTA records, but SeqSense analyses one "
            "sequence at a time. Keep the record you need or split the file "
            "into separate FASTA files."
        )

    return sequences[0]


__all__ = [
    "DNASequence",
    "EmptyFileError",
    "MalformedFastaError",
    "MultipleFastaRecordsError",
    "SequenceLoadingError",
    "SequenceValidationError",
    "UnsupportedFileFormatError",
    "load_pasted_sequence",
    "load_pasted_sequences",
    "load_sequence_from_file_bytes",
    "load_sequence_from_path",
    "load_sequences_from_file_bytes",
    "parse_fasta_records",
    "parse_fasta_text",
]
