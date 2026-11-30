"""Six-frame ORF map chart.

Why this module exists
----------------------
An ORF table answers *what* was found; a map answers *where*. This chart draws
one track for each of the six reading frames and places every detected ORF on
its track at its real position, so a reader can see at a glance which frames
carry genes and whether forward and reverse ORFs overlap.

Like the Phase 3-5 charts, the figure is built here rather than in ``app.py`` so
it can be unit-tested, and every value comes from an ``ORFAnalysis`` — nothing
is recalculated.

Reading the chart
-----------------
* Rows ``+1`` to ``+3`` are the forward strand read in the three possible
  frames; rows ``-1`` to ``-3`` are the reverse strand.
* The x-axis is the position in the **input** sequence, one-based and
  inclusive, matching the coordinates shown in the tables.
* Each ORF is an arrow. Its tail is the 5' end and its head is the 3' end of
  the coding region, so forward ORFs point right and reverse ORFs point left.
* An empty track is a real result: that frame was searched and contained no
  complete ORF.

Design decisions
----------------
* Matplotlib's object-oriented API with an explicit Agg canvas, never
  ``pyplot``, for the same reason as the earlier charts: no global state and no
  GUI backend inside a Streamlit server thread.
* Figure and axes backgrounds stay transparent so the page background shows
  through in either theme; ``theme="light"`` or ``"dark"`` selects the palette.
* The chart deliberately accepts an analysis with zero ORFs. Showing six empty
  tracks is more informative than hiding the figure, because it proves the
  search covered every frame.
"""

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.patches import FancyArrowPatch
from matplotlib.ticker import MaxNLocator

from .chart_theme import get_theme
from .orf_analysis import FORWARD_STRAND, ORFAnalysis, ORF


def _add_orf_arrow(axes, orf: ORF, color: str) -> None:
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
            arrowstyle="-|>,head_width=3.2,head_length=5",
            mutation_scale=1.6,
            linewidth=4.5,
            color=color,
            shrinkA=0,
            shrinkB=0,
            capstyle="butt",
        )
    )

    # Stagger labels by ORF order so nested ORFs sharing a stop codon do not
    # print on top of each other.
    label_offset = 7 + (int(orf.identifier.rsplit(".", 1)[-1]) - 1) % 2 * 8
    axes.annotate(
        orf.identifier,
        xy=((start + stop) / 2, 0.5),
        xytext=(0, label_offset),
        textcoords="offset points",
        ha="center",
        va="bottom",
        fontsize=7.5,
        color=color,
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

    figure = Figure(figsize=figsize, layout="constrained")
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
        # The track shows the whole sequence, so an ORF's position is read
        # against a visible baseline rather than floating in empty space.
        axes.plot(
            [1, sequence_length],
            [0.5, 0.5],
            color=palette.grid,
            linewidth=1.6,
            solid_capstyle="butt",
            zorder=0,
        )

        for orf in reading_frame.orfs:
            _add_orf_arrow(axes, orf, palette.accent)

        axes.text(
            -0.012,
            0.5,
            reading_frame.signed_frame,
            transform=axes.transAxes,
            ha="right",
            va="center",
            fontsize=9,
            fontweight="bold",
            color=palette.text,
        )

        # Only the bottom row needs tick labels; shared x makes the others
        # redundant and they would collide with the tracks.
        axes.tick_params(
            axis="x",
            colors=palette.muted_text,
            labelsize=8,
            labelbottom=row == len(axes_list) - 1,
        )
        for side in ("top", "right", "left"):
            axes.spines[side].set_visible(False)
        axes.spines["bottom"].set_visible(row == len(axes_list) - 1)
        axes.spines["bottom"].set_color(palette.grid)

        if reading_frame.orfs:
            axes.set_title(
                f"{len(reading_frame.orfs)} ORF"
                f"{'s' if len(reading_frame.orfs) != 1 else ''}",
                loc="right",
                fontsize=8,
                color=palette.muted_text,
                pad=2,
            )

    # Name the two strand groups once, rather than repeating "forward" on
    # every row label.
    axes_list[0].set_title(
        "Forward strand (5' → 3')", loc="left", fontsize=9, color=palette.muted_text
    )
    axes_list[3].set_title(
        "Reverse strand (5' → 3')", loc="left", fontsize=9, color=palette.muted_text
    )

    if not analysis.has_orfs:
        axes_list[2].text(
            0.5,
            0.5,
            "No complete ORFs found in any of the six reading frames",
            transform=axes_list[2].transAxes,
            ha="center",
            va="center",
            fontsize=10,
            color=palette.muted_text,
        )

    axes_list[-1].set_xlim(0.5, sequence_length + 0.5)
    axes_list[-1].xaxis.set_major_locator(MaxNLocator(integer=True, nbins=12))
    axes_list[-1].set_xlabel(
        "Position in input sequence (1-based, nt)", color=palette.text, fontsize=9
    )

    figure.suptitle(name, fontsize=12, color=palette.text)

    return figure


__all__ = ["build_orf_map_chart"]
