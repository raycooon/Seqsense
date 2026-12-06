"""Tests for the Phase 8 PDF scientific report.

The PDF is parsed with pypdf so these tests check what a reader can actually
find in the document: section text, calculated values, metadata, embedded
charts and footer page numbers. Charts are the same Matplotlib figures the page
uses; the report module only renders them.
"""

import re
from datetime import datetime, timezone
from io import BytesIO

import pytest
from pypdf import PdfReader

from src.gc_analysis import analyse_gc_content
from src.nucleotide_analysis import analyse_nucleotide_frequency
from src.orf_analysis import detect_orfs
from src.report_generator import SEQSENSE_VERSION, build_pdf_report
from src.sequence_loader import DNASequence
from src.sequence_transformations import transform_sequence

# AAA | ATG AAA TAA | CCC -> one ORF with protein MK at positions 4..12.
ORF_SEQUENCE = "AAAATGAAATAACCC"
NO_ORF_SEQUENCE = "AAACCCGGG"
FIXED_TIME = datetime(2026, 12, 4, 12, 0, tzinfo=timezone.utc)


def make_record(sequence: str, identifier: str = "report_demo") -> DNASequence:
    """A validated-looking record for report tests."""
    return DNASequence(
        identifier=identifier,
        description="PDF report test record",
        sequence=sequence,
        source_format="pasted",
    )


def build_report(
    sequence: str = ORF_SEQUENCE,
    *,
    identifier: str = "report_demo",
    window_size: int | None = 4,
    step_size: int | None = 4,
) -> bytes:
    """Run the analyses once and build a deterministic PDF."""
    record = make_record(sequence, identifier)
    frequency = analyse_nucleotide_frequency(record.sequence)
    gc = analyse_gc_content(
        record.sequence, window_size=window_size, step_size=step_size
    )
    orfs = detect_orfs(record.sequence)
    transformation = transform_sequence(record.sequence)
    return build_pdf_report(
        record,
        frequency,
        gc,
        orfs,
        transformation,
        source_label="Pasted sequence",
        generated_at=FIXED_TIME,
    )


def read_report(data: bytes) -> tuple[PdfReader, str]:
    """Return the parsed PDF and all extracted text, whitespace-normalised."""
    reader = PdfReader(BytesIO(data))
    text = "\n".join(page.extract_text() or "" for page in reader.pages)
    return reader, re.sub(r"[ \t]+", " ", text)


@pytest.fixture(scope="module")
def example_report() -> tuple[PdfReader, str]:
    return read_report(build_report())


def test_report_is_a_pdf(example_report) -> None:
    reader, _ = example_report

    assert isinstance(reader, PdfReader)
    assert len(reader.pages) >= 2


def test_pdf_binary_starts_with_the_pdf_signature() -> None:
    data = build_report()

    assert data.startswith(b"%PDF-")


def test_metadata_names_seqsense_and_the_sequence(example_report) -> None:
    reader, _ = example_report

    assert "SeqSense Sequence Analysis Report" in reader.metadata.title
    assert "report_demo" in reader.metadata.title
    assert reader.metadata.author == "SeqSense"
    assert reader.metadata.creator == f"SeqSense {SEQSENSE_VERSION}"
    assert "six-frame ORF" in reader.metadata.subject


def test_report_contains_every_required_section(example_report) -> None:
    _, text = example_report

    for heading in (
        "Sequence information",
        "Nucleotide analysis",
        "GC content analysis",
        "Reverse complement",
        "ORF analysis",
        "Report footer",
    ):
        assert heading in text


def test_header_contains_branding_title_date_and_identifier(example_report) -> None:
    _, text = example_report

    assert "SeqSense" in text
    assert "DNA Sequence Analysis Report" in text
    assert "4 December 2026, 12:00 UTC" in text
    assert "report_demo" in text


def test_sequence_information_and_original_sequence_are_present(example_report) -> None:
    _, text = example_report

    assert "Pasted sequence" in text
    assert "Input format" in text
    assert "ORIGINAL DNA SEQUENCE" in text
    assert "ATGAAATAA" in text


def test_nucleotide_and_gc_values_match_the_analysis(example_report) -> None:
    _, text = example_report

    # AAAATGAAATAACCC: A=9, T=2, G=1, C=3 out of 15.
    assert "60.00 %" in text
    assert "13.33 %" in text
    assert "26.67 %" in text
    assert "GC count" in text
    assert "4 nt window, 4 nt step" in text


def test_reverse_complement_strands_are_shown(example_report) -> None:
    _, text = example_report

    assert "ORIGINAL (5' -> 3')" in text
    assert "COMPLEMENT (5' -> 3', SAME ORDER)" in text
    assert "REVERSE COMPLEMENT (5' -> 3')" in text


def test_orf_table_contains_coordinates_and_protein(example_report) -> None:
    _, text = example_report

    assert "Complete ORFs detected" in text
    assert "ORF+1.1" in text
    assert "MK" in text
    assert "4" in text and "12" in text


def test_three_charts_are_embedded_as_images(example_report) -> None:
    reader, _ = example_report

    image_count = sum(len(page.images) for page in reader.pages)
    assert image_count >= 3


def test_footer_has_version_disclaimer_and_page_numbers(example_report) -> None:
    reader, text = example_report

    assert f"SeqSense v{SEQSENSE_VERSION}" in text
    assert "Research and teaching use only" in text
    pages_seen = re.findall(r"Page (\d+) of (\d+)", text)
    assert pages_seen
    assert int(pages_seen[0][1]) == len(reader.pages)
    assert {int(page) for page, _ in pages_seen} == set(
        range(1, len(reader.pages) + 1)
    )


def test_empty_orf_result_is_explained_and_still_mapped() -> None:
    reader, text = read_report(build_report(NO_ORF_SEQUENCE))

    assert "No complete open reading frames were detected" in text
    assert "Complete ORFs detected" in text
    assert sum(len(page.images) for page in reader.pages) >= 3


def test_missing_window_settings_are_stated_not_invented() -> None:
    data = build_report(window_size=None, step_size=None)
    reader, text = read_report(data)

    assert "No sliding-window analysis was computed" in text
    # Frequency and ORF map remain; there is no GC profile to draw.
    assert sum(len(page.images) for page in reader.pages) == 2


def test_undefined_gc_is_reported_as_undefined() -> None:
    _, text = read_report(build_report("NNNNNN", window_size=3, step_size=3))

    assert "Undefined (no canonical bases)" in text


def test_ambiguous_nucleotide_is_reported_separately() -> None:
    _, text = read_report(build_report("ATNNGC", window_size=3, step_size=3))

    assert "Ambiguous" in text
    assert "33.33 %" in text


def test_report_requires_a_record_and_all_analyses() -> None:
    record = make_record(ORF_SEQUENCE)
    frequency = analyse_nucleotide_frequency(record.sequence)
    gc = analyse_gc_content(record.sequence, window_size=4, step_size=4)
    orfs = detect_orfs(record.sequence)
    transformation = transform_sequence(record.sequence)

    with pytest.raises(TypeError, match="DNASequence"):
        build_pdf_report(
            None, frequency, gc, orfs, transformation  # type: ignore[arg-type]
        )
    with pytest.raises(TypeError, match="NucleotideAnalysis"):
        build_pdf_report(
            record, None, gc, orfs, transformation  # type: ignore[arg-type]
        )
    with pytest.raises(TypeError, match="GCAnalysis"):
        build_pdf_report(
            record, frequency, None, orfs, transformation  # type: ignore[arg-type]
        )
    with pytest.raises(TypeError, match="ORFAnalysis"):
        build_pdf_report(
            record, frequency, gc, None, transformation  # type: ignore[arg-type]
        )
    with pytest.raises(TypeError, match="SequenceTransformation"):
        build_pdf_report(
            record, frequency, gc, orfs, None  # type: ignore[arg-type]
        )


def test_a_long_sequence_paginates_instead_of_being_clipped() -> None:
    # 900 nt pushes the sequence and later sections onto more pages.
    data = build_report("ATGC" * 225, window_size=20, step_size=20)
    reader, _ = read_report(data)

    assert len(reader.pages) >= 4
