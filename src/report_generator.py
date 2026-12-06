"""A4 scientific PDF report for one SeqSense sequence record.

Why this module exists
----------------------
The CSV and FASTA exports are for further work; the PDF is the readable record
of an analysis. It gathers the active sequence, the four analyses, the three
existing charts and the reverse complement into one document that a student can
put in a research portfolio.

What it does not do
-------------------
Nothing biological is calculated here. The caller passes the objects the
analysis modules already returned, and this module only lays them out. That
keeps the report guaranteed to match the screen and keeps the science testable
without a PDF library.

Layout
------
A4 portrait, warm paper background, botanical ink and a sage rule, matching the
Swiss research editorial interface. Times and Helvetica replace Instrument
Serif and IBM Plex Sans because the PDF must embed fonts reliably without
network access; Courier stands in for IBM Plex Mono in sequence blocks.

Every page carries the SeqSense header and a footer with the version, a
scientific disclaimer and ``Page n of m``. The report is built with ReportLab's
Platypus flowables, so long sequences and long ORF tables page correctly instead
of being clipped.
"""

from __future__ import annotations

from datetime import datetime, timezone
from io import BytesIO
from typing import Sequence

from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import mm
from reportlab.pdfgen import canvas
from reportlab.platypus import (
    BaseDocTemplate,
    CondPageBreak,
    Flowable,
    Frame,
    HRFlowable,
    Image,
    PageTemplate,
    Paragraph,
    Spacer,
    Table,
    TableStyle,
)

from . import __version__
from .frequency_plot import build_frequency_bar_chart
from .gc_analysis import GCAnalysis
from .gc_plot import build_gc_profile_chart
from .nucleotide_analysis import NucleotideAnalysis
from .orf_analysis import ORFAnalysis
from .orf_plot import build_orf_map_chart
from .sequence_loader import DNASequence
from .sequence_transformations import SequenceTransformation

#: SeqSense version printed on the report footer and in the PDF metadata.
SEQSENSE_VERSION = __version__

PAGE_WIDTH, PAGE_HEIGHT = A4
MARGIN_X = 20 * mm
MARGIN_TOP = 28 * mm
MARGIN_BOTTOM = 22 * mm
CONTENT_WIDTH = PAGE_WIDTH - 2 * MARGIN_X

PAPER = colors.HexColor("#F5F2E9")
PAPER_HEX = "#F5F2E9"
INK = colors.HexColor("#19251D")
FOREST = colors.HexColor("#536C56")
MUTED = colors.HexColor("#667267")
RULE = colors.HexColor("#C9CEC1")
TINT = colors.HexColor("#E5E1D7")

#: Markup colours for Paragraph font tags (ReportLab accepts #RRGGBB).
FOREST_HEX = "#536C56"
MUTED_HEX = "#667267"

DISCLAIMER = (
    "For research and teaching use only. This report describes computational "
    "predictions from the submitted sequence; it is not a clinical or "
    "diagnostic result, and a predicted open reading frame is not a confirmed "
    "gene or protein."
)

STYLE_KICKER = ParagraphStyle(
    "ss-kicker",
    fontName="Helvetica-Bold",
    fontSize=7,
    leading=9,
    textColor=FOREST,
)
STYLE_BRAND = ParagraphStyle(
    "ss-brand",
    fontName="Times-Roman",
    fontSize=32,
    leading=34,
    textColor=INK,
    spaceBefore=2,
)
STYLE_TITLE = ParagraphStyle(
    "ss-title",
    fontName="Times-Roman",
    fontSize=22,
    leading=25,
    textColor=INK,
    spaceBefore=4,
)
STYLE_META = ParagraphStyle(
    "ss-meta",
    fontName="Helvetica",
    fontSize=8.5,
    leading=12,
    textColor=MUTED,
)
STYLE_SECTION = ParagraphStyle(
    "ss-section",
    fontName="Times-Roman",
    fontSize=17,
    leading=20,
    textColor=INK,
    spaceBefore=2,
    spaceAfter=2,
)
STYLE_BODY = ParagraphStyle(
    "ss-body",
    fontName="Helvetica",
    fontSize=9.2,
    leading=13.6,
    textColor=INK,
    alignment=TA_LEFT,
)
STYLE_SMALL = ParagraphStyle(
    "ss-small",
    fontName="Helvetica",
    fontSize=8,
    leading=11.4,
    textColor=MUTED,
)
STYLE_LABEL = ParagraphStyle(
    "ss-label",
    fontName="Helvetica-Bold",
    fontSize=7,
    leading=10,
    textColor=FOREST,
)
STYLE_MONO = ParagraphStyle(
    "ss-mono",
    fontName="Courier",
    fontSize=8,
    leading=10.6,
    textColor=INK,
)
STYLE_TABLE = ParagraphStyle(
    "ss-table",
    fontName="Helvetica",
    fontSize=8,
    leading=10.5,
    textColor=INK,
)
STYLE_TABLE_MONO = ParagraphStyle(
    "ss-table-mono",
    fontName="Courier",
    fontSize=7.2,
    leading=9.2,
    textColor=INK,
    wordWrap="CJK",
)
STYLE_TABLE_HEAD = ParagraphStyle(
    "ss-table-head",
    fontName="Helvetica-Bold",
    fontSize=7,
    leading=9,
    textColor=FOREST,
)


class _NumberedCanvas(canvas.Canvas):
    """Canvas that can print ``Page n of m`` after all pages are known."""

    def __init__(self, *args, **kwargs):
        canvas.Canvas.__init__(self, *args, **kwargs)
        self._saved_page_states: list[dict] = []

    def showPage(self):  # noqa: N802 - ReportLab's API name
        self._saved_page_states.append(dict(self.__dict__))
        self._startPage()

    def save(self):
        total_pages = len(self._saved_page_states)
        for state in self._saved_page_states:
            self.__dict__.update(state)
            _draw_footer(self, total_pages)
            canvas.Canvas.showPage(self)
        canvas.Canvas.save(self)


def _draw_header(pdf: canvas.Canvas, identifier: str) -> None:
    """Draw the running header and the paper field for one page."""
    pdf.saveState()
    pdf.setFillColor(PAPER)
    pdf.rect(0, 0, PAGE_WIDTH, PAGE_HEIGHT, fill=1, stroke=0)

    pdf.setStrokeColor(RULE)
    pdf.setLineWidth(0.5)
    pdf.line(MARGIN_X, PAGE_HEIGHT - 15 * mm, PAGE_WIDTH - MARGIN_X, PAGE_HEIGHT - 15 * mm)

    pdf.setFillColor(FOREST)
    pdf.setFont("Helvetica-Bold", 7)
    pdf.drawString(MARGIN_X, PAGE_HEIGHT - 12.4 * mm, "SEQSENSE")
    pdf.setFillColor(MUTED)
    pdf.setFont("Helvetica", 7)
    pdf.drawString(MARGIN_X + 43, PAGE_HEIGHT - 12.4 * mm, "DNA ANALYSIS")

    short_identifier = identifier if len(identifier) <= 46 else identifier[:45] + "…"
    pdf.drawRightString(
        PAGE_WIDTH - MARGIN_X,
        PAGE_HEIGHT - 12.4 * mm,
        _latin1(f"Sequence Analysis Report  ·  {short_identifier}"),
    )
    pdf.restoreState()


def _draw_footer(pdf: canvas.Canvas, total_pages: int) -> None:
    """Draw version, disclaimer and the page number on every page."""
    pdf.saveState()
    pdf.setStrokeColor(RULE)
    pdf.setLineWidth(0.5)
    pdf.line(MARGIN_X, 16 * mm, PAGE_WIDTH - MARGIN_X, 16 * mm)

    pdf.setFillColor(MUTED)
    pdf.setFont("Helvetica", 6.6)
    pdf.drawString(MARGIN_X, 11.2 * mm, f"SeqSense v{SEQSENSE_VERSION}")
    pdf.drawCentredString(
        PAGE_WIDTH / 2,
        11.2 * mm,
        "Research and teaching use only · not a clinical or diagnostic report",
    )
    pdf.drawRightString(
        PAGE_WIDTH - MARGIN_X,
        11.2 * mm,
        f"Page {pdf.getPageNumber()} of {total_pages}",
    )
    pdf.restoreState()


def _latin1(text: str) -> str:
    """Replace characters the built-in PDF fonts cannot draw."""
    return text.encode("latin-1", "replace").decode("latin-1")


def _paragraph(text: str, style: ParagraphStyle) -> Paragraph:
    """Escape dynamic text before handing it to a Paragraph."""
    return Paragraph(_escape(text), style)


def _escape(text: str) -> str:
    """Escape paragraph markup, then restore only the line breaks we add."""
    return (
        str(text)
        .replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
    )


def _sequence_block(sequence: str, *, width: int = 60) -> Paragraph:
    """Return a page-splittable monospace block for a nucleotide sequence."""
    lines = [sequence[index : index + width] for index in range(0, len(sequence), width)]
    return Paragraph("<br/>".join(_escape(line) for line in lines), STYLE_MONO)


def _section(number: str, title: str) -> list[Flowable]:
    """Return the editorial rule and heading that open a report section."""
    return [
        # A heading alone at the bottom of a page reads as an orphan; move it
        # with its first content instead when less than this much room remains.
        CondPageBreak(118),
        HRFlowable(
            width="100%",
            thickness=0.7,
            color=INK,
            spaceBefore=13,
            spaceAfter=7,
        ),
        Paragraph(
            f'<font name="Helvetica-Bold" size="8" color="{FOREST_HEX}">'
            f"{number}</font>&nbsp;&nbsp;&nbsp;{_escape(title)}",
            STYLE_SECTION,
        ),
        Spacer(1, 5),
    ]


def _facts_table(rows: Sequence[tuple[str, str]], *, label_width: float = 118) -> Table:
    """A flat two-column label/value table with hairline rules only."""
    data = [
        [
            Paragraph(_escape(label), STYLE_LABEL),
            Paragraph(_escape(value), STYLE_BODY),
        ]
        for label, value in rows
    ]
    table = Table(data, colWidths=[label_width, CONTENT_WIDTH - label_width])
    table.setStyle(
        TableStyle(
            [
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("LEFTPADDING", (0, 0), (-1, -1), 0),
                ("RIGHTPADDING", (0, 0), (0, -1), 8),
                ("RIGHTPADDING", (1, 0), (1, -1), 0),
                ("TOPPADDING", (0, 0), (-1, -1), 3.5),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 3.5),
                ("LINEBELOW", (0, 0), (-1, -2), 0.35, TINT),
            ]
        )
    )
    return table


def _data_table(
    headers: Sequence[str],
    rows: Sequence[Sequence[object]],
    widths: Sequence[float],
    *,
    mono_columns: Sequence[int] = (),
) -> Table:
    """A scientific table: sage header, hairline rows, no card fill."""
    header_cells = [Paragraph(_escape(header), STYLE_TABLE_HEAD) for header in headers]
    body_cells = []
    for row in rows:
        body_cells.append(
            [
                Paragraph(
                    _escape(value),
                    STYLE_TABLE_MONO if column in mono_columns else STYLE_TABLE,
                )
                for column, value in enumerate(row)
            ]
        )

    table = Table([header_cells, *body_cells], colWidths=list(widths), repeatRows=1)
    table.setStyle(
        TableStyle(
            [
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("LEFTPADDING", (0, 0), (-1, -1), 0),
                ("RIGHTPADDING", (0, 0), (-1, -1), 6),
                ("TOPPADDING", (0, 0), (-1, -1), 4),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
                ("LINEBELOW", (0, 0), (-1, 0), 0.7, FOREST),
                ("LINEBELOW", (0, 1), (-1, -1), 0.3, TINT),
            ]
        )
    )
    return table


def _chart_image(figure, width: float) -> Image:
    """Render an existing Matplotlib figure to PNG and size it for the page."""
    figure_width, figure_height = figure.get_size_inches()
    buffer = BytesIO()
    figure.savefig(
        buffer,
        format="png",
        dpi=200,
        facecolor=PAPER_HEX,
        edgecolor="none",
    )
    figure.clear()
    buffer.seek(0)
    image = Image(
        buffer,
        width=width,
        height=width * figure_height / figure_width,
    )
    image.hAlign = "CENTER"
    return image


def _format_generated_at(moment: datetime | None) -> str:
    """Format the generation timestamp in UTC, e.g. ``4 December 2026``."""
    if moment is None:
        moment = datetime.now(timezone.utc)
    if moment.tzinfo is None:
        moment = moment.replace(tzinfo=timezone.utc)
    moment = moment.astimezone(timezone.utc)
    return f"{moment.day} {moment.strftime('%B %Y, %H:%M UTC')}"


def _source_label(record: DNASequence, source_label: str | None) -> str:
    """Describe where the sequence came from in human-readable words."""
    if source_label:
        return source_label
    if record.source_format in {"fasta", "fa", "fna"}:
        return "FASTA upload"
    if record.source_format == "txt":
        return "TXT upload"
    if record.source_format == "pasted":
        return "Pasted sequence"
    return record.source_format or "Unknown source"


def _validate_inputs(
    record: DNASequence,
    frequency: NucleotideAnalysis,
    gc: GCAnalysis,
    orfs: ORFAnalysis,
    transformation: SequenceTransformation,
) -> None:
    """Fail clearly when a caller forgets to run an analysis first."""
    checks = (
        (record, DNASequence, "record"),
        (frequency, NucleotideAnalysis, "frequency"),
        (gc, GCAnalysis, "gc"),
        (orfs, ORFAnalysis, "orfs"),
        (transformation, SequenceTransformation, "transformation"),
    )
    for value, expected, name in checks:
        if not isinstance(value, expected):
            raise TypeError(
                f"{name} must be a {expected.__name__} produced by the analysis "
                f"modules, got {type(value).__name__}. Report generation never "
                "recalculates biology; run the analysis first."
            )


def build_pdf_report(
    record: DNASequence,
    frequency: NucleotideAnalysis,
    gc: GCAnalysis,
    orfs: ORFAnalysis,
    transformation: SequenceTransformation,
    *,
    source_label: str | None = None,
    generated_at: datetime | None = None,
) -> bytes:
    """Build the complete A4 PDF report and return its bytes.

    All five inputs are required because every section of the report must show
    the same results as the application. ``source_label`` lets the page say
    "Bundled example" instead of a bare format name. ``generated_at`` is
    explicit so tests can produce a stable document.

    The report includes the original sequence, nucleotide and GC tables, the
    three existing charts, the reverse complement and every detected ORF. When
    no ORF is found it says so and still prints the empty six-frame map.
    """
    _validate_inputs(record, frequency, gc, orfs, transformation)

    generated = _format_generated_at(generated_at)
    identifier = record.identifier
    source = _source_label(record, source_label)

    buffer = BytesIO()
    document = BaseDocTemplate(
        buffer,
        pagesize=A4,
        leftMargin=MARGIN_X,
        rightMargin=MARGIN_X,
        topMargin=MARGIN_TOP,
        bottomMargin=MARGIN_BOTTOM,
        title=f"SeqSense Sequence Analysis Report — {identifier}",
        author="SeqSense",
        subject=(
            "DNA sequence analysis: nucleotide composition, GC content, "
            "reverse complement and six-frame ORF detection"
        ),
        creator=f"SeqSense {SEQSENSE_VERSION}",
        keywords="DNA, nucleotide frequency, GC content, ORF, reverse complement",
    )

    frame = Frame(
        MARGIN_X,
        MARGIN_BOTTOM,
        CONTENT_WIDTH,
        PAGE_HEIGHT - MARGIN_TOP - MARGIN_BOTTOM,
        id="body",
        leftPadding=0,
        rightPadding=0,
        topPadding=0,
        bottomPadding=0,
    )
    document.addPageTemplates(
        [
            PageTemplate(
                id="report",
                frames=[frame],
                onPage=lambda pdf, doc: _draw_header(pdf, identifier),
            )
        ]
    )

    story: list[Flowable] = []
    story.extend(_header_block(identifier, generated))
    story.extend(_sequence_section(record, source))
    story.extend(_nucleotide_section(record, frequency))
    story.extend(_gc_section(record, gc))
    story.extend(_reverse_complement_section(record, transformation))
    story.extend(_orf_section(record, orfs))
    story.extend(_closing_section())

    document.build(story, canvasmaker=_NumberedCanvas)
    return buffer.getvalue()


def _header_block(identifier: str, generated: str) -> list[Flowable]:
    """Report header: branding, title, generation date and identifier."""
    return [
        Paragraph("SEQUENCE ANALYSIS REPORT", STYLE_KICKER),
        Paragraph(
            f'Seq<font name="Times-Italic" color="{FOREST_HEX}">Sense</font>',
            STYLE_BRAND,
        ),
        Spacer(1, 4),
        Paragraph("DNA Sequence Analysis Report", STYLE_TITLE),
        Spacer(1, 6),
        Paragraph(
            f"Generated {_escape(generated)}&nbsp;&nbsp;·&nbsp;&nbsp;"
            f"Sequence <b>{_escape(identifier)}</b>",
            STYLE_META,
        ),
        Spacer(1, 10),
        HRFlowable(width="100%", thickness=1.1, color=INK, spaceAfter=0),
    ]


def _sequence_section(record: DNASequence, source: str) -> list[Flowable]:
    """Section B: identity, provenance and the original DNA sequence."""
    story = _section("01", "Sequence information")
    story.append(
        _facts_table(
            [
                ("Sequence identifier", record.identifier),
                ("Description", record.description),
                ("Input format", record.source_format.upper()),
                ("Sequence length", f"{record.length} nt"),
                ("Source", source),
            ]
        )
    )
    story.append(Spacer(1, 10))
    story.append(Paragraph("ORIGINAL DNA SEQUENCE (5' -> 3')", STYLE_LABEL))
    story.append(Spacer(1, 4))
    story.append(_sequence_block(record.sequence))
    story.append(Spacer(1, 4))
    story.append(
        _paragraph(
            "Ambiguous IUPAC codes are shown exactly as submitted and are never "
            "resolved into a specific base.",
            STYLE_SMALL,
        )
    )
    return story


def _nucleotide_section(
    record: DNASequence, frequency: NucleotideAnalysis
) -> list[Flowable]:
    """Section C: counts and percentages plus the frequency chart."""
    story = _section("02", "Nucleotide analysis")
    rows = [
        (
            row.base,
            str(row.count),
            f"{row.percentage:.2f} %",
            "Ambiguous" if row.is_ambiguous else "Canonical",
        )
        for row in frequency.frequencies
    ]
    story.append(
        _data_table(
            ["Nucleotide", "Count", "Percentage", "Type"],
            rows,
            [90, 80, 100, CONTENT_WIDTH - 270],
        )
    )
    story.append(Spacer(1, 5))
    story.append(
        _paragraph(
            f"Percentages are shares of the full sequence length "
            f"({frequency.length} nt), including ambiguous positions. "
            f"Canonical bases: {frequency.canonical_count}; ambiguous: "
            f"{frequency.ambiguous_count}.",
            STYLE_SMALL,
        )
    )
    story.append(Spacer(1, 10))
    story.append(
        _chart_image(
            build_frequency_bar_chart(
                frequency,
                title=f"{record.identifier} — nucleotide frequency",
                theme="light",
                figsize=(7.0, 3.7),
            ),
            CONTENT_WIDTH * 0.75,
        )
    )
    story.append(Spacer(1, 2))
    story.append(
        _paragraph(
            "Figure 1. Canonical base counts, with ambiguous IUPAC codes shown "
            "separately when present.",
            STYLE_SMALL,
        )
    )
    return story


def _gc_section(record: DNASequence, gc: GCAnalysis) -> list[Flowable]:
    """Section D: overall GC, window settings and the GC profile chart."""
    overall = (
        "Undefined (no canonical bases)"
        if gc.gc_percentage is None
        else f"{gc.gc_percentage:.2f} %"
    )
    if gc.windows:
        windows = (
            f"{gc.window_size} nt window, {gc.step_size} nt step, "
            f"{len(gc.windows)} window(s) analysed"
        )
    else:
        windows = "No sliding-window analysis was computed."

    story = _section("03", "GC content analysis")
    story.append(
        _facts_table(
            [
                ("Overall GC content", overall),
                ("GC count", f"{gc.gc_count} of {gc.canonical_count} canonical nt"),
                ("Sequence length", f"{gc.length} nt"),
                ("Sliding-window settings", windows),
            ]
        )
    )
    story.append(Spacer(1, 6))
    story.append(
        _paragraph(
            "GC content uses A + T + G + C as its denominator, so ambiguity "
            "codes never count towards it. Window positions are 0-based starts "
            "with an exclusive end; only full-length windows are reported.",
            STYLE_SMALL,
        )
    )

    if gc.windows:
        story.append(Spacer(1, 10))
        story.append(
            _chart_image(
                build_gc_profile_chart(
                    gc,
                    title=(
                        f"{record.identifier} — GC content "
                        f"(window {gc.window_size} nt, step {gc.step_size} nt)"
                    ),
                    theme="light",
                    figsize=(8.6, 3.1),
                ),
                CONTENT_WIDTH * 0.86,
            )
        )
        story.append(Spacer(1, 2))
        story.append(
            _paragraph(
                "Figure 2. GC content across the sequence. The dashed line is "
                "the overall value; a gap is a window with no canonical bases, "
                "where GC content is undefined rather than zero.",
                STYLE_SMALL,
            )
        )
        if gc.undefined_windows:
            story.append(Spacer(1, 4))
            story.append(
                _paragraph(
                    f"{len(gc.undefined_windows)} window(s) contain no canonical "
                    "bases and have no defined GC percentage.",
                    STYLE_SMALL,
                )
            )
    return story


def _reverse_complement_section(
    record: DNASequence, transformation: SequenceTransformation
) -> list[Flowable]:
    """Section E: original, complement and reverse complement together."""
    story = _section("04", "Reverse complement")
    story.append(
        _paragraph(
            "The complementary strand in the same order, then read 5′ to 3′ the "
            "other way. IUPAC ambiguity codes are complemented, never resolved.",
            STYLE_BODY,
        )
    )
    for label, value, note in (
        (
            "ORIGINAL (5' -> 3')",
            transformation.original,
            f"{len(transformation.original)} nt",
        ),
        (
            "COMPLEMENT (5' -> 3', SAME ORDER)",
            transformation.complement,
            f"{len(transformation.complement)} nt",
        ),
        (
            "REVERSE COMPLEMENT (5' -> 3')",
            transformation.reverse_complement,
            f"{len(transformation.reverse_complement)} nt",
        ),
    ):
        story.append(Spacer(1, 10))
        story.append(
            Paragraph(
                f'<font name="Helvetica-Bold" size="7" color="{FOREST_HEX}">'
                f"{_escape(label)}</font>"
                f'&nbsp;&nbsp;<font name="Helvetica" size="7.5" color="{MUTED_HEX}">'
                f"{_escape(note)}</font>",
                STYLE_LABEL,
            )
        )
        story.append(Spacer(1, 3))
        story.append(_sequence_block(value))
    return story


def _orf_section(record: DNASequence, orfs: ORFAnalysis) -> list[Flowable]:
    """Section F: ORF counts, coordinates, proteins and the six-frame map."""
    story = _section("05", "ORF analysis")
    longest = orfs.longest_orf
    story.append(
        _facts_table(
            [
                ("Complete ORFs detected", str(orfs.count)),
                ("Forward strand", str(len(orfs.forward_orfs))),
                ("Reverse strand", str(len(orfs.reverse_orfs))),
                (
                    "Longest ORF",
                    "None" if longest is None else f"{longest.length} nt",
                ),
                ("Incomplete start codons", str(orfs.incomplete_start_count)),
            ]
        )
    )
    story.append(Spacer(1, 5))
    story.append(
        _paragraph(
            "Only complete ATG-to-stop ORFs are reported. Coordinates are "
            "one-based and inclusive on the original forward sequence, for both "
            "strands. Proteins include the start methionine and exclude the "
            "terminal stop codon.",
            STYLE_SMALL,
        )
    )

    if orfs.has_orfs:
        rows = [
            (
                orf.identifier,
                "Forward (+)" if orf.strand == "+" else "Reverse (-)",
                orf.signed_frame,
                str(orf.start_1based),
                str(orf.stop_1based),
                str(orf.length),
                str(orf.protein_length),
                orf.protein_sequence,
            )
            for orf in orfs.orfs
        ]
        story.append(Spacer(1, 10))
        story.append(
            _data_table(
                [
                    "ORF",
                    "Strand",
                    "Frame",
                    "Start",
                    "Stop",
                    "Length (nt)",
                    "Protein (aa)",
                    "Protein translation",
                ],
                rows,
                [52, 50, 34, 30, 30, 48, 46, CONTENT_WIDTH - 290],
                mono_columns=(0, 7),
            )
        )
        if any(orf.has_ambiguous_bases for orf in orfs.orfs):
            story.append(Spacer(1, 4))
            story.append(
                _paragraph(
                    "One or more ORFs contain ambiguous bases. Codons are "
                    "translated as X unless every possible expansion codes for "
                    "the same amino acid.",
                    STYLE_SMALL,
                )
            )
    else:
        story.append(Spacer(1, 8))
        story.append(
            _paragraph(
                "No complete open reading frames were detected in the six "
                "reading frames. Every ORF needs an ATG followed by an "
                "in-frame TAA, TAG or TGA.",
                STYLE_BODY,
            )
        )

    story.append(Spacer(1, 10))
    story.append(
        _chart_image(
            build_orf_map_chart(
                orfs,
                title=f"{record.identifier} — six-frame ORF map",
                theme="light",
                figsize=(12.6, 5.9),
            ),
            CONTENT_WIDTH,
        )
    )
    story.append(Spacer(1, 2))
    story.append(
        _paragraph(
            "Figure 3. Six-frame map on the original forward coordinates. "
            "Forward ORFs use the sage accent and reverse ORFs the terracotta "
            "accent; empty tracks show that the frame was searched.",
            STYLE_SMALL,
        )
    )
    return story


def _closing_section() -> list[Flowable]:
    """Section G: explicit version and scientific disclaimer at the end."""
    return [
        HRFlowable(
            width="100%",
            thickness=0.7,
            color=INK,
            spaceBefore=16,
            spaceAfter=7,
        ),
        Paragraph("06&nbsp;&nbsp;&nbsp;Report footer", STYLE_SECTION),
        Spacer(1, 6),
        _facts_table(
            [
                ("SeqSense version", SEQSENSE_VERSION),
                ("Report format", "A4 PDF, generated from the active sequence"),
            ]
        ),
        Spacer(1, 8),
        _paragraph(DISCLAIMER, STYLE_SMALL),
    ]


__all__ = ["SEQSENSE_VERSION", "build_pdf_report"]
