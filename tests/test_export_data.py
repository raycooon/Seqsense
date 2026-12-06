"""Tests for the Phase 8 CSV and FASTA export builders.

Every value here is derived from an analysis object produced by the existing
biological modules. These tests check formatting and file-format correctness,
not the biology itself, which is covered by the Phase 3-6 suites.
"""

from io import StringIO

import pandas as pd
import pytest
from Bio import SeqIO

from src.export_data import (
    GC_COLUMNS,
    NUCLEOTIDE_COLUMNS,
    ORF_COLUMNS,
    NoORFsAvailableError,
    fasta_complement,
    fasta_orf_nucleotides,
    fasta_orf_proteins,
    fasta_original_sequence,
    fasta_reverse_complement,
    gc_content_csv,
    gc_content_table,
    nucleotide_frequency_csv,
    nucleotide_frequency_table,
    orf_results_csv,
    orf_results_table,
    safe_filename_stem,
)
from src.gc_analysis import analyse_gc_content
from src.nucleotide_analysis import analyse_nucleotide_frequency
from src.orf_analysis import detect_orfs
from src.sequence_loader import DNASequence
from src.sequence_transformations import transform_sequence

# AAA | ATG AAA TAA | CCC -> one complete ORF at one-based positions 4..12.
ORF_SEQUENCE = "AAAATGAAATAACCC"
NO_ORF_SEQUENCE = "AAACCCGGG"


def sample_record(
    sequence: str = ORF_SEQUENCE,
    *,
    identifier: str = "demo_record",
    source_format: str = "pasted",
) -> DNASequence:
    """A loaded-looking record for export tests."""
    return DNASequence(
        identifier=identifier,
        description="export test record",
        sequence=sequence,
        source_format=source_format,
    )


def parse_fasta(text: str) -> list:
    """Parse FASTA text back into records with Biopython."""
    return list(SeqIO.parse(StringIO(text), "fasta"))


def test_nucleotide_csv_has_the_documented_columns() -> None:
    analysis = analyse_nucleotide_frequency("ATGC")

    table = pd.read_csv(StringIO(nucleotide_frequency_csv(analysis)))

    assert tuple(table.columns) == NUCLEOTIDE_COLUMNS


def test_nucleotide_counts_and_percentages_are_the_calculated_values() -> None:
    analysis = analyse_nucleotide_frequency("AAAACCCCGGGGTTTT")

    table = nucleotide_frequency_table(analysis)

    assert dict(zip(table["Nucleotide"], table["Count"])) == {
        "A": 4,
        "T": 4,
        "G": 4,
        "C": 4,
    }
    assert list(table["Percentage (%)"]) == [25.0, 25.0, 25.0, 25.0]
    assert list(table["Total Sequence Length (nt)"]) == [16, 16, 16, 16]
    assert list(table["Type"]) == ["canonical"] * 4


def test_nucleotide_csv_keeps_full_precision_and_ambiguous_rows() -> None:
    # 6 nt: A, T, N, N, G, C. Canonical percentages use the full length.
    analysis = analyse_nucleotide_frequency("ATNNGC")

    table = nucleotide_frequency_table(analysis)

    assert list(table["Nucleotide"]) == ["A", "T", "G", "C", "N"]
    assert table.loc[table["Nucleotide"] == "N", "Count"].item() == 2
    assert table.loc[table["Nucleotide"] == "N", "Type"].item() == "ambiguous"
    assert table.loc[table["Nucleotide"] == "A", "Percentage (%)"].item() == pytest.approx(
        100 / 6
    )
    assert list(table["Total Sequence Length (nt)"]) == [6] * 5


def test_gc_csv_contains_overall_values_and_each_window() -> None:
    analysis = analyse_gc_content("GGCCATAT", window_size=4, step_size=4)

    table = pd.read_csv(StringIO(gc_content_csv(analysis)))

    assert tuple(table.columns) == GC_COLUMNS
    assert len(table) == 2
    assert list(table["Overall GC (%)"]) == [50.0, 50.0]
    assert list(table["GC Count"]) == [4, 4]
    assert list(table["Sequence Length (nt)"]) == [8, 8]
    assert list(table["Start (0-based)"]) == [0, 4]
    assert list(table["End (exclusive)"]) == [4, 8]
    assert list(table["Window GC (%)"]) == [100.0, 0.0]


def test_gc_csv_without_windows_has_one_overall_row() -> None:
    analysis = analyse_gc_content("GGCC")

    table = gc_content_table(analysis)

    assert len(table) == 1
    assert table.iloc[0]["Overall GC (%)"] == 100.0
    assert table.iloc[0]["GC Count"] == 4
    assert table.iloc[0]["Sequence Length (nt)"] == 4
    assert pd.isna(table.iloc[0]["Window"])
    assert pd.isna(table.iloc[0]["Window GC (%)"])


def test_undefined_gc_is_exported_as_an_empty_value_not_zero() -> None:
    analysis = analyse_gc_content("NNNN", window_size=2, step_size=2)

    table = gc_content_table(analysis)

    assert pd.isna(table.iloc[0]["Overall GC (%)"])
    assert table["Window"].notna().all()
    assert table["Window GC (%)"].isna().all()


def test_orf_csv_columns_and_calculated_values() -> None:
    analysis = detect_orfs(ORF_SEQUENCE)

    table = pd.read_csv(StringIO(orf_results_csv(analysis)))

    assert tuple(table.columns) == ORF_COLUMNS
    assert len(table) == 1
    row = table.iloc[0]
    assert row["ORF Identifier"] == "ORF+1.1"
    assert row["Strand"] == "+"
    assert row["Reading Frame"] == 1
    assert row["Start (1-based)"] == 4
    assert row["Stop (1-based)"] == 12
    assert row["DNA Length (nt)"] == 9
    assert row["Protein Length (aa)"] == 2
    assert row["DNA Sequence"] == "ATGAAATAA"
    assert row["Protein Sequence"] == "MK"


def test_empty_orf_csv_has_headers_and_no_rows() -> None:
    analysis = detect_orfs(NO_ORF_SEQUENCE)

    table = orf_results_table(analysis)
    text = orf_results_csv(analysis)

    assert len(table) == 0
    assert tuple(table.columns) == ORF_COLUMNS
    assert text.strip().splitlines() == [",".join(ORF_COLUMNS)]


def test_original_fasta_round_trips_and_wraps_at_sixty() -> None:
    record = sample_record("ATGC" * 40, identifier="long_record")

    text = fasta_original_sequence(record)
    records = parse_fasta(text)

    assert len(records) == 1
    assert records[0].id == "long_record_original"
    assert str(records[0].seq) == "ATGC" * 40
    assert "original DNA sequence" in records[0].description
    assert all(len(line) <= 60 for line in text.splitlines() if not line.startswith(">"))


def test_complement_and_reverse_complement_fasta_are_distinct() -> None:
    record = sample_record("ATGC")
    transformation = transform_sequence(record.sequence)

    complement = parse_fasta(fasta_complement(record, transformation))[0]
    reverse = parse_fasta(fasta_reverse_complement(record, transformation))[0]

    assert str(complement.seq) == "TACG"
    assert str(reverse.seq) == "GCAT"
    assert complement.id == "demo_record_complement"
    assert reverse.id == "demo_record_reverse_complement"
    assert "not reversed" in complement.description
    assert "reverse complement" in reverse.description


def test_orf_nucleotide_fasta_has_one_record_per_orf() -> None:
    record = sample_record()
    analysis = detect_orfs(record.sequence)

    records = parse_fasta(fasta_orf_nucleotides(record, analysis))

    assert len(records) == analysis.count
    assert records[0].id == "demo_record_ORF+1.1"
    assert str(records[0].seq) == "ATGAAATAA"
    assert "positions 4..12" in records[0].description
    assert "nucleotide sequence" in records[0].description


def test_orf_protein_fasta_is_labelled_as_protein() -> None:
    record = sample_record()
    analysis = detect_orfs(record.sequence)

    records = parse_fasta(fasta_orf_proteins(record, analysis))

    assert len(records) == analysis.count
    assert records[0].id == "demo_record_ORF+1.1_protein"
    assert str(records[0].seq) == "MK"
    assert "protein translation" in records[0].description
    assert "2 aa" in records[0].description


def test_orf_fasta_refuses_an_empty_result_with_an_explanation() -> None:
    record = sample_record(NO_ORF_SEQUENCE)
    analysis = detect_orfs(record.sequence)

    with pytest.raises(NoORFsAvailableError, match="No complete open reading frames"):
        fasta_orf_nucleotides(record, analysis)
    with pytest.raises(NoORFsAvailableError, match="No complete open reading frames"):
        fasta_orf_proteins(record, analysis)


def test_export_builders_reject_missing_analysis_data() -> None:
    record = sample_record()
    transformation = transform_sequence(record.sequence)

    with pytest.raises(TypeError, match="NucleotideAnalysis"):
        nucleotide_frequency_table(None)
    with pytest.raises(TypeError, match="GCAnalysis"):
        gc_content_table(None)
    with pytest.raises(TypeError, match="ORFAnalysis"):
        orf_results_table(None)
    with pytest.raises(TypeError, match="DNASequence"):
        fasta_original_sequence(None)
    with pytest.raises(TypeError, match="SequenceTransformation"):
        fasta_complement(record, None)
    with pytest.raises(TypeError, match="SequenceTransformation"):
        fasta_reverse_complement(record, None)


def test_safe_filename_stem_removes_unsafe_characters() -> None:
    assert safe_filename_stem("seq sense/1") == "seq_sense_1"
    assert safe_filename_stem("  ...  ") == "seqsense"
    assert safe_filename_stem(None) == "seqsense"
