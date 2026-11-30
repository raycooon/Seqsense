"""Tests for src/sequence_loader.py.

The loader is the boundary between user input (bytes from an uploaded file or
a pasted string) and the rest of SeqSense. These tests cover the three input
routes, the FASTA record fields, and every error case the interface must show.
"""

from dataclasses import FrozenInstanceError
from pathlib import Path

import pytest

from src.sequence_loader import (
    DNASequence,
    EmptyFileError,
    MalformedFastaError,
    MultipleFastaRecordsError,
    SequenceLoadingError,
    UnsupportedFileFormatError,
    load_pasted_sequence,
    load_pasted_sequences,
    load_sequence_from_file_bytes,
    load_sequence_from_path,
    load_sequences_from_file_bytes,
    parse_fasta_records,
    parse_fasta_text,
)
from src.sequence_validator import EmptySequenceError, InvalidSequenceError

PROJECT_ROOT = Path(__file__).resolve().parents[1]
EXAMPLE_FASTA = PROJECT_ROOT / "data" / "example.fasta"


# --- FASTA text parsing -----------------------------------------------------

def test_fasta_keeps_identifier_and_description():
    fasta_text = ">my_sequence a short example record\nACGTACGT\n"

    sequence = parse_fasta_text(fasta_text)

    assert sequence.identifier == "my_sequence"
    # Biopython's .description is the whole header without the leading ">".
    assert sequence.description == "my_sequence a short example record"
    assert sequence.sequence == "ACGTACGT"
    assert sequence.source_format == "fasta"


def test_fasta_joins_a_wrapped_sequence():
    fasta_text = ">wrapped\nACGTACGT\nACGTACGT\n"

    assert parse_fasta_text(fasta_text).sequence == "ACGTACGTACGTACGT"
    assert parse_fasta_text(fasta_text).length == 16


def test_fasta_lowercase_sequence_is_uppercased():
    assert parse_fasta_text(">lower\nacgtn\n").sequence == "ACGTN"


def test_fasta_tolerates_blank_lines_and_leading_blank_lines():
    fasta_text = "\n\n>spaced description here\nACGT\n\nACGT\n\n"

    sequence = parse_fasta_text(fasta_text)

    assert sequence.sequence == "ACGTACGT"
    assert sequence.identifier == "spaced"


def test_fasta_tolerates_spaces_and_tabs_inside_sequence_lines():
    assert parse_fasta_text(">messy\nAC GT\nAC\tGT\n").sequence == "ACGTACGT"


def test_headerless_fasta_is_rejected():
    # Plain sequence text in a .fasta file is not valid FASTA.
    with pytest.raises(MalformedFastaError) as error:
        parse_fasta_text("ACGTACGT\n")

    assert ">" in str(error.value)


def test_fasta_with_empty_header_identifier_is_rejected():
    with pytest.raises(MalformedFastaError) as error:
        parse_fasta_text(">\nACGT\n")

    assert "identifier" in str(error.value).lower()


def test_fasta_with_only_a_header_reports_empty_sequence():
    with pytest.raises(EmptySequenceError):
        parse_fasta_text(">only_a_header\n")


def test_fasta_with_two_records_is_rejected():
    fasta_text = ">first\nACGT\n>second\nTTTT\n"

    with pytest.raises(MultipleFastaRecordsError) as error:
        parse_fasta_text(fasta_text)

    assert "2" in str(error.value)


def test_fasta_with_invalid_nucleotide_is_rejected():
    with pytest.raises(InvalidSequenceError) as error:
        parse_fasta_text(">bad\nACGTX\n")

    assert error.value.invalid_letters == ("X",)


def test_project_example_fasta_parses():
    sequence = parse_fasta_text(EXAMPLE_FASTA.read_text(encoding="utf-8"))

    assert sequence.identifier == "seqsense_example"
    assert sequence.length == 114
    assert sequence.sequence.startswith("ATG")
    assert sequence.sequence.endswith("TAA")


# --- Uploaded files ---------------------------------------------------------

def test_txt_file_uses_the_file_stem_as_identifier():
    sequence = load_sequence_from_file_bytes(b"atg cgt\n", "my_dna.txt")

    assert sequence.identifier == "my_dna"
    assert sequence.sequence == "ATGCGT"
    assert sequence.source_format == "txt"
    assert "my_dna.txt" in sequence.description


def test_txt_file_containing_fasta_is_parsed_as_fasta():
    # A FASTA file saved with a .txt extension should still work.
    sequence = load_sequence_from_file_bytes(b">real_id desc\nACGT\n", "renamed.txt")

    assert sequence.identifier == "real_id"
    assert sequence.source_format == "fasta"


@pytest.mark.parametrize("extension", [".fasta", ".fa", ".fna", ".fas", ".FASTA"])
def test_fasta_extensions_are_supported(extension):
    sequence = load_sequence_from_file_bytes(b">id\nACGT\n", f"file{extension}")

    assert sequence.source_format == "fasta"
    assert sequence.sequence == "ACGT"


def test_crlf_line_endings_are_handled():
    sequence = load_sequence_from_file_bytes(b">id\r\nACGT\r\nTTTT\r\n", "windows.fasta")

    assert sequence.sequence == "ACGTTTTT"


def test_utf8_bom_is_removed():
    # Some Windows editors prefix the file with a byte-order mark.
    sequence = load_sequence_from_file_bytes(b"\xef\xbb\xbf>id\nACGT\n", "bom.fasta")

    assert sequence.identifier == "id"
    assert sequence.sequence == "ACGT"


def test_unsupported_extension_is_rejected_with_supported_list():
    with pytest.raises(UnsupportedFileFormatError) as error:
        load_sequence_from_file_bytes(b"ACGT", "notes.csv")

    message = str(error.value)
    assert ".csv" in message
    assert ".fasta" in message
    assert ".txt" in message


def test_file_without_extension_is_rejected():
    with pytest.raises(UnsupportedFileFormatError):
        load_sequence_from_file_bytes(b"ACGT", "sequence")


def test_empty_file_is_rejected():
    with pytest.raises(EmptyFileError):
        load_sequence_from_file_bytes(b"", "empty.fasta")


def test_whitespace_only_file_is_rejected():
    with pytest.raises(EmptyFileError):
        load_sequence_from_file_bytes(b"  \n\n\t\n", "blank.txt")


def test_file_that_is_not_utf8_is_rejected():
    with pytest.raises(SequenceLoadingError) as error:
        load_sequence_from_file_bytes(b">id\n\xff\xfeACGT\n", "binary.fasta")

    assert "UTF-8" in str(error.value)


# --- Files on disk ----------------------------------------------------------

def test_load_sequence_from_path(tmp_path):
    fasta_file = tmp_path / "sample.fasta"
    fasta_file.write_text(">disk_record description\nACGTACGT\n", encoding="utf-8")

    sequence = load_sequence_from_path(fasta_file)

    assert sequence.identifier == "disk_record"
    assert sequence.sequence == "ACGTACGT"
    assert sequence.length == 8


def test_missing_file_reports_a_clear_error(tmp_path):
    with pytest.raises(SequenceLoadingError) as error:
        load_sequence_from_path(tmp_path / "does_not_exist.fasta")

    assert "not found" in str(error.value).lower()


# --- Pasted text ------------------------------------------------------------

def test_pasted_plain_sequence_uses_default_identifier():
    sequence = load_pasted_sequence("atg cgt\n")

    assert sequence.identifier == "pasted_sequence"
    assert sequence.sequence == "ATGCGT"
    assert sequence.source_format == "pasted"


def test_pasted_plain_sequence_can_have_a_custom_identifier():
    sequence = load_pasted_sequence("ACGT", identifier="my_paste")

    assert sequence.identifier == "my_paste"


def test_pasted_fasta_keeps_its_own_identifier():
    sequence = load_pasted_sequence(">pasted_fasta_id some description\nACGTN\n")

    assert sequence.identifier == "pasted_fasta_id"
    assert sequence.description == "pasted_fasta_id some description"
    assert sequence.sequence == "ACGTN"
    assert sequence.source_format == "fasta"


def test_pasted_empty_text_is_rejected():
    with pytest.raises(EmptySequenceError):
        load_pasted_sequence("   \n\t ")


def test_pasted_invalid_sequence_is_rejected():
    with pytest.raises(InvalidSequenceError):
        load_pasted_sequence("ACGT!!")


# --- Multi-record loading ---------------------------------------------------

def test_parse_fasta_records_keeps_every_record_in_file_order():
    fasta_text = ">first one\nACGT\n>second two\nATGC\n>third\nNNNN\n"

    records = parse_fasta_records(fasta_text)

    assert [record.identifier for record in records] == ["first", "second", "third"]
    assert [record.sequence for record in records] == ["ACGT", "ATGC", "NNNN"]
    assert [record.description for record in records] == [
        "first one",
        "second two",
        "third",
    ]
    assert all(record.source_format == "fasta" for record in records)


def test_parse_fasta_records_handles_one_record():
    records = parse_fasta_records(">only\nACGT\n")

    assert len(records) == 1
    assert records[0].identifier == "only"


def test_parse_fasta_records_rejects_a_headerless_file():
    with pytest.raises(MalformedFastaError):
        parse_fasta_records("ACGT\n")


def test_parse_fasta_records_rejects_an_unnamed_record():
    # One unnamed record makes the selector ambiguous, so the whole file is
    # rejected rather than offering an entry with a blank label.
    with pytest.raises(MalformedFastaError) as error:
        parse_fasta_records(">named\nACGT\n>\nTTTT\n")

    assert "identifier" in str(error.value).lower()


def test_parse_fasta_records_rejects_the_whole_file_if_one_record_is_invalid():
    with pytest.raises(InvalidSequenceError):
        parse_fasta_records(">good\nACGT\n>bad\nACGTX\n")


def test_load_sequences_from_bytes_returns_all_fasta_records():
    data = b">first\nACGT\n>second\nATGC\n"

    records = load_sequences_from_file_bytes(data, "multi.fasta")

    assert [record.identifier for record in records] == ["first", "second"]
    assert [record.length for record in records] == [4, 4]


def test_load_sequences_from_txt_returns_one_record():
    records = load_sequences_from_file_bytes(b"atg cgt\n", "single.txt")

    assert len(records) == 1
    assert records[0].identifier == "single"
    assert records[0].sequence == "ATGCGT"


def test_load_sequences_from_txt_containing_multiple_fasta_records():
    data = b">one\nACGT\n>two\nTTTT\n"

    records = load_sequences_from_file_bytes(data, "renamed.txt")

    assert [record.identifier for record in records] == ["one", "two"]


def test_single_record_loader_still_rejects_multiple_records():
    data = b">first\nACGT\n>second\nATGC\n"

    with pytest.raises(MultipleFastaRecordsError):
        load_sequence_from_file_bytes(data, "multi.fasta")


def test_load_pasted_sequences_returns_one_plain_sequence():
    records = load_pasted_sequences("atg cgt\n")

    assert len(records) == 1
    assert records[0].identifier == "pasted_sequence"
    assert records[0].source_format == "pasted"


def test_load_pasted_sequences_keeps_multiple_fasta_records():
    records = load_pasted_sequences(">one\nACGT\n>two\nATGC\n")

    assert [record.identifier for record in records] == ["one", "two"]
    assert [record.sequence for record in records] == ["ACGT", "ATGC"]


def test_single_pasted_loader_still_rejects_multiple_fasta_records():
    with pytest.raises(MultipleFastaRecordsError):
        load_pasted_sequence(">one\nACGT\n>two\nATGC\n")


# --- Shared result object ---------------------------------------------------

def test_loaded_sequence_is_immutable_dataclass():
    sequence = load_pasted_sequence("ACGT")

    assert isinstance(sequence, DNASequence)
    with pytest.raises(FrozenInstanceError):
        sequence.sequence = "TTTT"  # frozen dataclass refuses mutation
