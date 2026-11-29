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
"""

from math import nan

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator

from .gc_analysis import GCAnalysis

#: SeqSense accent, matching the nucleotide frequency bars.
GC_LINE_COLOR = "#2E7D6F"
#: Muted grey for the overall-GC reference line.
REFERENCE_COLOR = "#8A94A0"


def build_gc_profile_chart(
    analysis: GCAnalysis,
    *,
    title: str | None = None,
    figsize: tuple[float, float] = (10.0, 4.0),
) -> Figure:
    """Return a GC-content-across-the-sequence line chart.

    Requires an analysis built with window settings::

        analysis = analyse_gc_content(sequence, window_size=20, step_size=10)
        figure = build_gc_profile_chart(analysis)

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

    name = title if title is not None else (
        f"GC content (window {analysis.window_size} nt, step {analysis.step_size} nt)"
    )

    figure = Figure(figsize=figsize, layout="constrained")
    # Attaching the canvas makes the figure renderable to PNG/SVG, which is
    # what st.pyplot() and fig.savefig() need.
    FigureCanvasAgg(figure)
    axes = figure.subplots()

    starts = [window.start for window in analysis.windows]
    # NaN is how Matplotlib draws a gap: the line stops before the missing
    # point and resumes after it.
    percentages = [
        nan if window.gc_percentage is None else window.gc_percentage
        for window in analysis.windows
    ]

    axes.plot(
        starts,
        percentages,
        color=GC_LINE_COLOR,
        linewidth=1.8,
        marker="o",
        markersize=4.5,
        markerfacecolor="white",
        markeredgewidth=1.4,
        label="Window GC",
    )

    # The overall value is the reference a reader compares each window with.
    if analysis.gc_percentage is not None:
        axes.axhline(
            analysis.gc_percentage,
            color=REFERENCE_COLOR,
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
            color="#5A6673",
        )

    axes.set_title(name, fontsize=12, color="#1F2A33", pad=12)
    axes.set_xlabel("Window start position (0-based, nt)", color="#3A4552", fontsize=10)
    axes.set_ylabel("GC content (%)", color="#3A4552", fontsize=10)

    # GC content always runs from 0 to 100 %, so the axis is fixed. That keeps
    # two profiles visually comparable.
    axes.set_ylim(0, 100)
    axes.set_yticks(range(0, 101, 20))

    # Window starts are nucleotide indices, so fractional ticks are meaningless.
    axes.xaxis.set_major_locator(MaxNLocator(integer=True))

    axes.yaxis.grid(True, alpha=0.25)
    axes.set_axisbelow(True)
    for side in ("top", "right"):
        axes.spines[side].set_visible(False)
    axes.tick_params(colors="#5A6673", labelsize=9)

    # Only add a legend when there is something to explain; with an undefined
    # overall percentage there is just the one line.
    if axes.get_legend_handles_labels()[1]:
        axes.legend(frameon=False, fontsize=9, loc="best")

    return figure


__all__ = ["GC_LINE_COLOR", "REFERENCE_COLOR", "build_gc_profile_chart"]
