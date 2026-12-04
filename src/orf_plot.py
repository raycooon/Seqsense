"""Six-frame ORF map chart.

Why this module exists
----------------------
An ORF table answers *what* was found; a map answers *where*. This chart draws
one horizontal track for each of the six reading frames and places every
detected ORF on its track at its real position, so a reader can see at a glance
which frames carry genes and whether forward and reverse ORFs overlap.

Like the Phase 3-5 charts, the figure is built here rather than in ``app.py`` so
it can be unit-tested, and every value comes from an ``ORFAnalysis`` — nothing
is recalculated.

Reading the chart
-----------------
* Rows ``+1`` to ``+3`` are the forward strand read in the three possible
  frames; rows ``-1`` to ``-3`` are the reverse strand.
* The x-axis is the position in the **input** sequence, one-based and
  inclusive, matching the coordinates shown in the tables.
* The pale band across every track is the part of the sequence that is not
  inside a reported ORF. ORFs are drawn over it as arrows labelled with their
  identifier and start-stop coordinates. Each arrow points from its 5' end to
  its 3' end, so forward ORFs point right and reverse ORFs point left.
* An empty track is a real result: that frame was searched and contained no
  complete ORF.

Design decisions
----------------
* Matplotlib's object-oriented API with an explicit Agg canvas, never
  ``pyplot``, for the same reason as the earlier charts: no global state and no
  GUI backend inside a Streamlit server thread.
* Figure and axes backgrounds stay transparent so the page's paper colour shows
  through; ``theme="light"`` or ``"dark"`` selects the palette.
* Typography is deliberately split: DejaVu Serif for titles and DejaVu Sans
  Mono for coordinates, matching the editorial serif and monospace pairing on
  the page.
* The chart deliberately accepts an analysis with zero ORFs. Showing six empty
  tracks is more informative than hiding the figure, because it proves the
  search covered every frame.
"""

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.patches import FancyArrowPatch, Patch
from matplotlib.ticker import MaxNLocator

from .chart_theme import get_theme
from .orf_analysis import FORWARD_STRAND, ORF, ORFAnalysis

SERIF = "DejaVu Serif"
MONO = "DejaVu Sans Mono"


def _add_orf_arrow(
    axes,
    orf: ORF,
    color: str,
    muted_text: str,
    *,
    show_coordinates: bool = True,
) -> None:
    """Draw one ORF as an arrow that points from its 5' end to its 3' end."""
    start = orf.start_1based
    stop = orf.stop_1based

    # On the forward strand the 5' end is the lower coordinate. On the reverse
    # strand the ORF is read the other way, so its 5' end is the higher one.
    if orf.strand == FORWARD_STRAND:
        five_prime, three_prime = start, stop
    else:
        five_prime, three_prime = stop, start

    axes.add_patch(
        FancyArrowPatch(
            (five_prime, 0.5),
            (three_prime, 0.5),
            arrowstyle="-|>,head_width=2.8,head_length=5",
            mutation_scale=1.9,
            linewidth=7.0,
            color=color,
            shrinkA=0,
            shrinkB=0,
            capstyle="butt",
            joinstyle="miter",
            zorder=3,
        )
    )

    # Stagger labels by ORF order so nested ORFs sharing a stop codon do not
    # print on top of each other.
    stagger = (int(orf.identifier.rsplit(".", 1)[-1]) - 1) % 2
    axes.annotate(
        orf.identifier,
        xy=((start + stop) / 2, 0.5),
        xytext=(0, 10 + stagger * 8),
        textcoords="offset points",
        ha="center",
        va="bottom",
        fontsize=7.2,
        fontfamily=MONO,
        color=color,
        zorder=4,
    )
    if show_coordinates:
        axes.annotate(
            f"{start}–{stop}",
            xy=((start + stop) / 2, 0.5),
            xytext=(0, -9 - stagger * 8),
            textcoords="offset points",
            ha="center",
            va="top",
            fontsize=6.4,
            fontfamily=MONO,
            color=muted_text,
            zorder=4,
        )


def build_orf_map_chart(
    analysis: ORFAnalysis,
    *,
    title: str | None = None,
    figsize: tuple[float, float] = (10.0, 4.4),
    theme: str = "light",
) -> Figure:
    """Return a six-frame map of the ORFs in ``analysis``.

    ``theme`` is ``"light"`` or ``"dark"``; an unknown name raises ``ValueError``.
    An analysis with no ORFs still produces a chart with six empty tracks and a
    note saying that no complete ORF was found.
    """
    palette = get_theme(theme)
    name = title if title is not None else "Open reading frames across six frames"

    figure = Figure(figsize=figsize, dpi=140, layout="constrained")
    # Attaching the canvas makes the figure renderable for st.pyplot() and
    # figure.savefig().
    FigureCanvasAgg(figure)
    figure.patch.set_alpha(0)

    axes_list = figure.subplots(nrows=6, ncols=1, sharex=True)
    sequence_length = len(analysis.sequence)

    for row, (axes, reading_frame) in enumerate(zip(axes_list, analysis.frames)):
        axes.patch.set_alpha(0)
        axes.set_ylim(0, 1)
        axes.set_yticks([])

        # The pale track is the non-ORF part of the sequence. Drawing it from
        # edge to edge makes the searched region visible even in a frame with
        # no ORFs.
        axes.axhspan(0.38, 0.62, color=palette.non_orf, linewidth=0, zorder=0)

        frame_color = (
            palette.accent
            if reading_frame.signed_frame.startswith("+")
            else palette.reverse_accent
        )
        for orf in reading_frame.orfs:
            # Forward and reverse ORFs use different accents so the strand is
            # readable even before the frame labels are examined. The arrow
            # still points from the 5' end to the 3' end in both cases.
            color = (
                palette.accent
                if orf.strand == FORWARD_STRAND
                else palette.reverse_accent
            )
            _add_orf_arrow(
                axes,
                orf,
                color,
                palette.muted_text,
                show_coordinates=len(reading_frame.orfs) <= 4,
            )

        # This label is added last so it remains the final Text object on the
        # axes; the unit tests use that position to read the row names.
        axes.text(
            -0.016,
            0.5,
            reading_frame.signed_frame,
            transform=axes.transAxes,
            ha="right",
            va="center",
            fontsize=9,
            fontfamily=MONO,
            fontweight="normal",
            color=frame_color,
        )

        # A short coordinate ruler sits on every track. Only the bottom row
        # carries numbers, so the map reads as one shared axis without
        # repeating labels six times.
        axes.tick_params(
            axis="x",
            colors=palette.muted_text,
            labelsize=7,
            length=2.5,
            width=0.7,
            direction="out",
            top=row != len(axes_list) - 1,
            bottom=row == len(axes_list) - 1,
            labelbottom=row == len(axes_list) - 1,
            labeltop=False,
        )
        axes.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=12))
        for side in ("right", "left"):
            axes.spines[side].set_visible(False)
        axes.spines["top"].set_visible(row != len(axes_list) - 1)
        axes.spines["top"].set_color(palette.grid)
        axes.spines["top"].set_linewidth(0.6)
        axes.spines["bottom"].set_visible(row == len(axes_list) - 1)
        axes.spines["bottom"].set_color(palette.grid)
        axes.spines["bottom"].set_linewidth(0.8)

        if reading_frame.orfs:
            axes.set_title(
                f"{len(reading_frame.orfs)} ORF"
                f"{'s' if len(reading_frame.orfs) != 1 else ''}",
                loc="right",
                fontsize=7,
                fontfamily=MONO,
                color=palette.muted_text,
                pad=3,
            )

    # Name the two strand groups once, rather than repeating "forward" on
    # every row label.
    for row, label, color in (
        (0, "FORWARD STRAND  ·  5′ → 3′", palette.accent),
        (3, "REVERSE STRAND  ·  5′ → 3′", palette.reverse_accent),
    ):
        axes_list[row].set_title(
            label,
            loc="left",
            fontsize=7.2,
            fontfamily=MONO,
            color=color,
            pad=12,
        )

    if not analysis.has_orfs:
        axes_list[2].text(
            0.5,
            0.5,
            "No complete ORFs found in any of the six reading frames",
            transform=axes_list[2].transAxes,
            ha="center",
            va="center",
            fontsize=9,
            fontfamily=SERIF,
            color=palette.muted_text,
        )

    axes_list[-1].set_xlim(0.5, sequence_length + 0.5)
    axes_list[-1].set_xlabel(
        "Position in input sequence (1-based, nt)",
        color=palette.muted_text,
        fontsize=8,
        fontfamily=MONO,
        labelpad=6,
    )
    for label in axes_list[-1].get_xticklabels():
        label.set_fontfamily(MONO)

    if analysis.has_orfs:
        legend = figure.legend(
            handles=[
                Patch(facecolor=palette.accent, label="Forward ORF"),
                Patch(facecolor=palette.reverse_accent, label="Reverse ORF"),
                Patch(facecolor=palette.non_orf, label="Non-ORF region"),
            ],
            loc="outside lower center",
            ncol=3,
            frameon=False,
            fontsize=8,
            handlelength=1.4,
            columnspacing=1.8,
        )
        for text in legend.get_texts():
            text.set_color(palette.muted_text)

    figure.suptitle(
        name,
        fontsize=11.5,
        fontweight="normal",
        fontfamily=SERIF,
        color=palette.text,
    )

    return figure


__all__ = ["build_orf_map_chart"]
