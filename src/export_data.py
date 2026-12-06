"""Machine-readable exports for the SeqSense analyses.

Why this module exists
----------------------
Phase 8 lets a reader take SeqSense's results away: nucleotide composition and
GC content as CSV tables, and the sequences themselves as FASTA. Everything in
this module is pure: it accepts the analysis objects the biological modules
already produced and turns them into text. Nothing is recalculated, so an
export can never disagree with the page it was downloaded from.

Design decisions
----------------
* **Analysis stays elsewhere.** No counting, GC arithmetic or ORF detection is
  repeated here. Each builder takes a finished ``NucleotideAnalysis``,
  ``GCAnalysis`` or ``ORFAnalysis`` and only reformats it.
* **Biopython writes FASTA.** ``Bio.SeqIO`` is the project's sequence-format
  library, so wrapping and record syntax come from it rather than from a
  hand-rolled string builder.
* **CSV via pandas.** The analysis objects already expose ``to_dataframe()``
  for display; the export tables below use explicit column names that are
  clearer in a spreadsheet than the abbreviated on-screen ones.
* **Empty ORF results are not disguised.** An ORF CSV with only a header row is
  a valid, honest table, but an ORF FASTA file with no records would look like
  a broken download. The FASTA builders raise ``NoORFsAvailableError`` so the
  interface can explain the result instead.
* **Percentages keep full precision.** The screen rounds to two decimals;
  exports keep the calculated value so downstream calculations are not
  silently altered.
"""

from __future__ import annotations

import re
from io import StringIO

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from .gc_analysis import GCAnalysis
from .nucleotide_analysis import NucleotideAnalysis
from .orf_analysis import ORFAnalysis
from .sequence_loader import DNASequence
from .sequence_transformations import SequenceTransformation

#: Columns of the nucleotide frequency CSV.
NUCLEOTIDE_COLUMNS = (
    "Nucleotide",
    "Count",
    "Percentage (%)",
    "Total Sequence Length (nt)",
    "Type",
)

#: Columns of the GC content CSV. Overall values repeat on every window row so
#: the file stays a single, flat table; undefined window percentages stay empty.
GC_COLUMNS = (
    "Overall GC (%)",
    "GC Count",
    "Sequence Length (nt)",
    "Canonical Bases",
    "Window",
    "Start (0-based)",
    "End (exclusive)",
    "Window GC Count",
    "Window Canonical Bases",
    "Window GC (%)",
)

#: Columns of the ORF results CSV.
ORF_COLUMNS = (
    "ORF Identifier",
    "Strand",
    "Reading Frame",
    "Start (1-based)",
    "Stop (1-based)",
    "DNA Length (nt)",
    "Protein Length (aa)",
    "DNA Sequence",
    "Protein Sequence",
)


class NoORFsAvailableError(ValueError):
    """Raised when an ORF-only export is requested but no ORF was detected."""


def _require_analysis(analysis: object, expected_type: type, name: str) -> None:
    """Reject missing analyses with a message that names what is needed."""
    if not isinstance(analysis, expected_type):
        raise TypeError(
            f"{name} must be a {expected_type.__name__} from the analysis "
            f"modules, got {type(analysis).__name__}. Run the analysis before "
            "exporting it."
        )


def nucleotide_frequency_table(analysis: NucleotideAnalysis) -> pd.DataFrame:
    """Return one row per base (canonical and ambiguous) with its share.

    ``Percentage (%)`` is the exact value calculated by Phase 3, measured
    against the full sequence length.
    """
    _require_analysis(analysis, NucleotideAnalysis, "analysis")
    return pd.DataFrame(
        [
            {
                "Nucleotide": row.base,
                "Count": row.count,
                "Percentage (%)": row.percentage,
                "Total Sequence Length (nt)": analysis.length,
                "Type": "ambiguous" if row.is_ambiguous else "canonical",
            }
            for row in analysis.frequencies
        ],
        columns=list(NUCLEOTIDE_COLUMNS),
    )


def nucleotide_frequency_csv(analysis: NucleotideAnalysis) -> str:
    """Serialise the nucleotide frequency table as CSV text."""
    return nucleotide_frequency_table(analysis).to_csv(index=False)


def gc_content_table(analysis: GCAnalysis) -> pd.DataFrame:
    """Return overall GC statistics together with every sliding window.

    Overall values are repeated per window so the CSV is a single flat table.
    When the analysis has no windows, one row carries the overall values and
    leaves the window columns empty. An undefined GC percentage is ``None``,
    which pandas writes as an empty field rather than a misleading zero.
    """
    _require_analysis(analysis, GCAnalysis, "analysis")

    overall = {
        "Overall GC (%)": analysis.gc_percentage,
        "GC Count": analysis.gc_count,
        "Sequence Length (nt)": analysis.length,
        "Canonical Bases": analysis.canonical_count,
    }

    if not analysis.windows:
        return pd.DataFrame([{**overall}], columns=list(GC_COLUMNS))

    return pd.DataFrame(
        [
            {
                **overall,
                "Window": number,
                "Start (0-based)": window.start,
                "End (exclusive)": window.end,
                "Window GC Count": window.gc_count,
                "Window Canonical Bases": window.canonical_count,
                "Window GC (%)": window.gc_percentage,
            }
            for number, window in enumerate(analysis.windows, start=1)
        ],
        columns=list(GC_COLUMNS),
    )


def gc_content_csv(analysis: GCAnalysis) -> str:
    """Serialise the GC content table as CSV text."""
    return gc_content_table(analysis).to_csv(index=False)


def orf_results_table(analysis: ORFAnalysis) -> pd.DataFrame:
    """Return every detected ORF with coordinates and both sequences.

    An analysis with no ORFs returns an empty table that still has the correct
    column names; the interface chooses whether to offer that file.
    """
    _require_analysis(analysis, ORFAnalysis, "analysis")
    return pd.DataFrame(
        [
            {
                "ORF Identifier": orf.identifier,
                "Strand": orf.strand,
                "Reading Frame": orf.frame,
                "Start (1-based)": orf.start_1based,
                "Stop (1-based)": orf.stop_1based,
                "DNA Length (nt)": orf.length,
                "Protein Length (aa)": orf.protein_length,
                "DNA Sequence": orf.dna_sequence,
                "Protein Sequence": orf.protein_sequence,
            }
            for orf in analysis.orfs
        ],
        columns=list(ORF_COLUMNS),
    )


def orf_results_csv(analysis: ORFAnalysis) -> str:
    """Serialise the ORF table as CSV text (header only when none were found)."""
    return orf_results_table(analysis).to_csv(index=False)


def safe_filename_stem(identifier: str | None, fallback: str = "seqsense") -> str:
    """Turn a sequence identifier into a safe download-file stem."""
    stem = re.sub(r"[^A-Za-z0-9._-]+", "_", (identifier or "").strip())
    stem = stem.strip("._-")[:80]
    return stem or fallback


def _fasta_id(identifier: str, suffix: str = "") -> str:
    """Build a whitespace-free FASTA identifier from a record identifier."""
    stem = safe_filename_stem(identifier)
    return f"{stem}_{suffix}" if suffix else stem


def _write_fasta(records: list[SeqRecord]) -> str:
    """Write SeqRecords as wrapped FASTA text with Biopython."""
    handle = StringIO()
    SeqIO.write(records, handle, "fasta")
    return handle.getvalue()


def _nucleotide_record(
    identifier: str, sequence: str, description: str
) -> SeqRecord:
    """One nucleotide FASTA record with an explicit, single-line description."""
    return SeqRecord(Seq(sequence), id=identifier, description=description)


def fasta_original_sequence(record: DNASequence) -> str:
    """Return the active DNA sequence as a one-record FASTA file."""
    if not isinstance(record, DNASequence):
        raise TypeError("record must be a DNASequence loaded by SeqSense.")
    return _write_fasta(
        [
            _nucleotide_record(
                _fasta_id(record.identifier, "original"),
                record.sequence,
                f"original DNA sequence | {record.length} nt | "
                f"{record.source_format.upper()} input",
            )
        ]
    )


def fasta_complement(record: DNASequence, transformation: SequenceTransformation) -> str:
    """Return the complementary strand (same order, not reversed) as FASTA."""
    if not isinstance(record, DNASequence):
        raise TypeError("record must be a DNASequence loaded by SeqSense.")
    if not isinstance(transformation, SequenceTransformation):
        raise TypeError(
            "transformation must be a SequenceTransformation from "
            "transform_sequence() before exporting."
        )
    return _write_fasta(
        [
            _nucleotide_record(
                _fasta_id(record.identifier, "complement"),
                transformation.complement,
                f"complementary strand, 5'->3' (not reversed) | "
                f"{record.length} nt",
            )
        ]
    )


def fasta_reverse_complement(
    record: DNASequence, transformation: SequenceTransformation
) -> str:
    """Return the reverse complement (partner strand, 5'->3') as FASTA."""
    if not isinstance(record, DNASequence):
        raise TypeError("record must be a DNASequence loaded by SeqSense.")
    if not isinstance(transformation, SequenceTransformation):
        raise TypeError(
            "transformation must be a SequenceTransformation from "
            "transform_sequence() before exporting."
        )
    return _write_fasta(
        [
            _nucleotide_record(
                _fasta_id(record.identifier, "reverse_complement"),
                transformation.reverse_complement,
                f"reverse complement, 5'->3' | {record.length} nt",
            )
        ]
    )


def _require_orfs(analysis: ORFAnalysis) -> None:
    """Raise the export-specific error when an ORF analysis is empty."""
    _require_analysis(analysis, ORFAnalysis, "analysis")
    if not analysis.has_orfs:
        raise NoORFsAvailableError(
            "No complete open reading frames were detected, so there are no "
            "ORF sequences to export."
        )


def fasta_orf_nucleotides(record: DNASequence, analysis: ORFAnalysis) -> str:
    """Return every detected ORF as a nucleotide FASTA record.

    Raises
    ------
    NoORFsAvailableError
        If the analysis contains no complete ORFs, because an empty download
        would suggest a failed export rather than a real biological result.
    """
    if not isinstance(record, DNASequence):
        raise TypeError("record must be a DNASequence loaded by SeqSense.")
    _require_orfs(analysis)
    return _write_fasta(
        [
            _nucleotide_record(
                _fasta_id(record.identifier, orf.identifier),
                orf.dna_sequence,
                f"{orf.identifier} | "
                f"{'forward (+)' if orf.strand == '+' else 'reverse (-)'} "
                f"frame {orf.signed_frame} | positions {orf.coordinates_text} "
                f"| {orf.length} nt | ORF nucleotide sequence",
            )
            for orf in analysis.orfs
        ]
    )


def fasta_orf_proteins(record: DNASequence, analysis: ORFAnalysis) -> str:
    """Return every detected ORF's translation as a protein FASTA record.

    The identifier carries a ``_protein`` suffix and the description says
    "protein translation", so nucleotide and protein files cannot be confused.
    """
    if not isinstance(record, DNASequence):
        raise TypeError("record must be a DNASequence loaded by SeqSense.")
    _require_orfs(analysis)
    return _write_fasta(
        [
            _nucleotide_record(
                _fasta_id(record.identifier, f"{orf.identifier}_protein"),
                orf.protein_sequence,
                f"{orf.identifier} | "
                f"{'forward (+)' if orf.strand == '+' else 'reverse (-)'} "
                f"frame {orf.signed_frame} | positions {orf.coordinates_text} "
                f"| {orf.protein_length} aa | protein translation "
                "(terminal stop removed)",
            )
            for orf in analysis.orfs
        ]
    )


__all__ = [
    "GC_COLUMNS",
    "NUCLEOTIDE_COLUMNS",
    "ORF_COLUMNS",
    "NoORFsAvailableError",
    "fasta_complement",
    "fasta_orf_nucleotides",
    "fasta_orf_proteins",
    "fasta_original_sequence",
    "fasta_reverse_complement",
    "gc_content_csv",
    "gc_content_table",
    "nucleotide_frequency_csv",
    "nucleotide_frequency_table",
    "orf_results_csv",
    "orf_results_table",
    "safe_filename_stem",
]
