"""Line chart for the sliding-window GC profile.

Why this module exists
----------------------
A GC profile is only readable as a picture: a table of ten window percentages
hides the shape of the sequence, while a line makes a sudden GC-rich stretch
obvious. Like the Phase 3 chart, this lives beside the analysis instead of
inside ``app.py``, so the figure can be unit-tested and the Streamlit page only
calls one function.

Reading the chart
-----------------
* The x-axis is the **start** of each window, 0-based (see
  ``src/gc_analysis.py`` for the coordinate convention).
* The y-axis is GC content in percent. It spans the full 0-100 range so two
  charts from different sequences can be compared without rescaling.
* The solid line joins the window values. A window with no canonical bases has
  no GC value, so the line breaks there instead of dipping to 0 — a gap means
  "not measurable", not "AT-rich".
* The dashed horizontal line is the overall GC content, which shows at a glance
  whether a region is above or below the sequence average.

Design decisions
----------------
* Figures are built with Matplotlib's object-oriented API and an explicit Agg
  canvas, never ``pyplot``. ``pyplot`` keeps global state and a GUI backend,
  which is unreliable inside a Streamlit server thread; the Agg canvas renders
  the same everywhere and needs no display.
* Every value shown comes from a ``GCAnalysis``; nothing is recalculated here,
  so the chart and the table can never disagree.
* ``theme="light"`` or ``theme="dark"`` selects a palette from ``chart_theme``.
  The figure and axes backgrounds are transparent so the chart sits on the page
  background in either theme rather than drawing a white card.
"""

from math import nan

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator

from .chart_theme import LIGHT_THEME, get_theme
from .gc_analysis import GCAnalysis

#: Accent used for the profile line in the light theme (also the SeqSense
#: accent in the nucleotide frequency bars).
GC_LINE_COLOR = LIGHT_THEME.accent
#: Muted grey for the overall-GC reference line in the light theme.
REFERENCE_COLOR = LIGHT_THEME.secondary


def build_gc_profile_chart(
    analysis: GCAnalysis,
    *,
    title: str | None = None,
    figsize: tuple[float, float] = (10.0, 4.0),
    theme: str = "light",
) -> Figure:
    """Return a GC-content-across-the-sequence line chart.

    Requires an analysis built with window settings::

        analysis = analyse_gc_content(sequence, window_size=20, step_size=10)
        figure = build_gc_profile_chart(analysis, theme="dark")

    ``theme`` is ``"light"`` or ``"dark"``; an unknown name raises ``ValueError``.

    Raises
    ------
    ValueError
        If ``analysis`` has no windows, because there is nothing to plot. The
        message names the fix rather than returning an empty chart.
    """
    if not analysis.windows:
        raise ValueError(
            "This analysis has no sliding windows. Call "
            "analyse_gc_content(sequence, window_size=..., step_size=...) "
            "before building a GC profile chart."
        )

    palette = get_theme(theme)
    name = title if title is not None else (
        f"GC content (window {analysis.window_size} nt, step {analysis.step_size} nt)"
    )

    # Higher DPI keeps the line and labels crisp at page width without
    # changing any coordinate or percentage.
    figure = Figure(figsize=figsize, dpi=140, layout="constrained")
    # Attaching the canvas makes the figure renderable to PNG/SVG, which is
    # what st.pyplot() and fig.savefig() need.
    FigureCanvasAgg(figure)
    axes = figure.subplots()

    # Transparent patches let the page colour show through, so there is no
    # white chart card in dark mode. See ``chart_theme``.
    figure.patch.set_alpha(0)
    axes.patch.set_alpha(0)

    starts = [window.start for window in analysis.windows]
    # NaN is how Matplotlib draws a gap: the line stops before the missing
    # point and resumes after it.
    percentages = [
        nan if window.gc_percentage is None else window.gc_percentage
        for window in analysis.windows
    ]

    # A very light fill under the profile gives the curve a body without
    # competing with the reference line or the grid. NaN gaps stay gaps.
    axes.fill_between(
        starts,
        percentages,
        0,
        color=palette.accent,
        alpha=0.13,
        linewidth=0,
        zorder=1,
    )
    axes.plot(
        starts,
        percentages,
        color=palette.accent,
        linewidth=1.7,
        marker="o",
        markersize=3.6,
        markerfacecolor=palette.accent,
        markeredgewidth=0,
        label="Window GC",
        zorder=2,
    )

    # The overall value is the reference a reader compares each window with.
    if analysis.gc_percentage is not None:
        axes.axhline(
            analysis.gc_percentage,
            color=palette.secondary,
            linestyle="--",
            linewidth=1.2,
            label=f"Overall GC ({analysis.gc_percentage:.1f} %)",
        )

    if all(window.gc_percentage is None for window in analysis.windows):
        # Without this note an all-ambiguous sequence would look like a broken
        # chart rather than a sequence that cannot be measured.
        axes.text(
            0.5,
            0.5,
            "No window contains a canonical base",
            transform=axes.transAxes,
            ha="center",
            va="center",
            fontsize=11,
            color=palette.muted_text,
        )

    axes.set_title(
        name,
        fontsize=12,
        fontweight="normal",
        fontfamily="DejaVu Serif",
        color=palette.text,
        pad=12,
    )
    axes.set_xlabel(
        "Window start position (0-based, nt)",
        color=palette.muted_text,
        fontsize=9.2,
        fontfamily="DejaVu Sans Mono",
    )
    axes.set_ylabel(
        "GC content (%)",
        color=palette.muted_text,
        fontsize=9.2,
        fontfamily="DejaVu Sans Mono",
    )

    # GC content always runs from 0 to 100 %, so the axis is fixed. That keeps
    # two profiles visually comparable.
    axes.set_ylim(0, 100)
    axes.set_yticks(range(0, 101, 20))

    # Window starts are nucleotide indices, so fractional ticks are meaningless.
    axes.xaxis.set_major_locator(MaxNLocator(integer=True))
    # A single window spans less than one nucleotide, so the automatic locator
    # falls back to fractional ticks. Use the one real start position instead.
    if len(starts) == 1:
        axes.set_xticks(starts)

    axes.yaxis.grid(True, color=palette.grid, alpha=0.6, linewidth=0.7)
    axes.set_axisbelow(True)
    for side in ("top", "right"):
        axes.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        axes.spines[side].set_color(palette.grid)
        axes.spines[side].set_linewidth(0.8)
    axes.tick_params(colors=palette.muted_text, labelsize=9)
    for label in axes.get_xticklabels() + axes.get_yticklabels():
        label.set_fontfamily("DejaVu Sans Mono")

    # Only add a legend when there is something to explain; with an undefined
    # overall percentage there is just the one line.
    if axes.get_legend_handles_labels()[1]:
        legend = axes.legend(frameon=False, fontsize=9, loc="best")
        for text in legend.get_texts():
            text.set_color(palette.text)

    return figure


__all__ = ["GC_LINE_COLOR", "REFERENCE_COLOR", "build_gc_profile_chart"]
