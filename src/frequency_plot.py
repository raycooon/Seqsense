"""Bar chart for nucleotide frequency results.

Why this module exists
----------------------
Turning a ``NucleotideAnalysis`` into a picture is presentation work, so it
lives beside the analysis instead of inside ``app.py``. Keeping it here means
the chart can be unit-tested (bar heights, labels, legend) without launching a
browser, and the Streamlit page only has to call one function.

Design decision: no ``pyplot``
------------------------------
The module builds figures with Matplotlib's object-oriented API and attaches
an Agg canvas explicitly. ``pyplot`` keeps global state and a GUI backend such
as Tk, which is unreliable when code runs in a Streamlit server thread or on a
machine without a display. A figure with its own Agg canvas renders the same
everywhere and never opens a window.
"""

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator

from .nucleotide_analysis import NucleotideAnalysis

CANONICAL_COLOR = "#2E7D6F"
AMBIGUOUS_COLOR = "#8A94A0"


def build_frequency_bar_chart(
    analysis: NucleotideAnalysis,
    *,
    title: str | None = None,
    figsize: tuple[float, float] = (7.0, 4.0),
) -> Figure:
    """Return a bar chart of base counts for one nucleotide analysis.

    Canonical bases (A, T, G, C) use the SeqSense accent colour. Ambiguity
    codes that are present get their own grey bars, which makes it visually
    obvious that part of the sequence is not one of the four standard bases.
    Canonical bases with a count of zero are still drawn so the reader can see
    that the base is absent rather than wondering where it went.
    """
    name = title if title is not None else f"Nucleotide frequency ({analysis.length} nt)"

    figure = Figure(figsize=figsize, layout="constrained")
    # Attaching the canvas lets the figure be rendered to PNG/SVG later, which
    # is what st.pyplot() and fig.savefig() require.
    FigureCanvasAgg(figure)
    axes = figure.subplots()

    bases = [row.base for row in analysis.frequencies]
    counts = [row.count for row in analysis.frequencies]
    colors = [
        AMBIGUOUS_COLOR if row.is_ambiguous else CANONICAL_COLOR
        for row in analysis.frequencies
    ]

    bars = axes.bar(bases, counts, color=colors, width=0.62)

    # Write the exact count above each bar: the eye compares heights well but
    # cannot read precise values off an axis.
    axes.bar_label(bars, padding=2, fontsize=9, color="#3A4552")

    axes.set_title(name, fontsize=12, color="#1F2A33", pad=12)
    axes.set_xlabel("Base", color="#3A4552")
    axes.set_ylabel("Count (nt)", color="#3A4552")

    # Counts are whole numbers, so integer ticks avoid "2.5 nucleotides".
    axes.yaxis.set_major_locator(MaxNLocator(integer=True))
    axes.set_ylim(0, max(counts) * 1.18 if max(counts) > 0 else 1)

    axes.yaxis.grid(True, alpha=0.25)
    axes.set_axisbelow(True)
    for side in ("top", "right"):
        axes.spines[side].set_visible(False)
    axes.tick_params(colors="#5A6673", labelsize=9)

    # A legend is only useful when both bar types are on screen.
    if analysis.has_ambiguous_bases:
        # Patch handles carry their own colour, so the legend swatches match the
        # bars exactly (empty bar() calls render with surprising colours).
        axes.legend(
            handles=[
                Patch(facecolor=CANONICAL_COLOR, label="Canonical (A, C, G, T)"),
                Patch(facecolor=AMBIGUOUS_COLOR, label="Ambiguous (IUPAC code)"),
            ],
            loc="upper right",
            frameon=False,
            fontsize=9,
        )

    return figure


__all__ = ["AMBIGUOUS_COLOR", "CANONICAL_COLOR", "build_frequency_bar_chart"]
