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

Theming
-------
``theme="light"`` (the default) and ``theme="dark"`` select a palette from
``chart_theme``. The figure and axes backgrounds are transparent, so the chart
sits on the page background in either theme instead of drawing a white card.
"""

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator

from .chart_theme import LIGHT_THEME, get_theme
from .nucleotide_analysis import NucleotideAnalysis

#: Bar colours of the light theme, kept as module constants for reuse.
CANONICAL_COLOR = LIGHT_THEME.accent
AMBIGUOUS_COLOR = LIGHT_THEME.secondary


def build_frequency_bar_chart(
    analysis: NucleotideAnalysis,
    *,
    title: str | None = None,
    figsize: tuple[float, float] = (7.0, 4.0),
    theme: str = "light",
) -> Figure:
    """Return a bar chart of base counts for one nucleotide analysis.

    Canonical bases (A, T, G, C) use the SeqSense accent colour. Ambiguity
    codes that are present get their own grey bars, which makes it visually
    obvious that part of the sequence is not one of the four standard bases.
    Canonical bases with a count of zero are still drawn so the reader can see
    that the base is absent rather than wondering where it went.

    ``theme`` is ``"light"`` or ``"dark"``; an unknown name raises ``ValueError``.
    """
    palette = get_theme(theme)
    name = title if title is not None else f"Nucleotide frequency ({analysis.length} nt)"

    # A higher DPI keeps labels crisp when the chart is scaled to the page
    # width; it changes sharpness only, never the data or layout units.
    figure = Figure(figsize=figsize, dpi=140, layout="constrained")
    # Attaching the canvas lets the figure be rendered to PNG/SVG later, which
    # is what st.pyplot() and fig.savefig() require.
    FigureCanvasAgg(figure)
    axes = figure.subplots()

    # Transparent patches let the page colour show through, so the chart has no
    # white card edge in dark mode. See ``chart_theme``.
    figure.patch.set_alpha(0)
    axes.patch.set_alpha(0)

    bases = [row.base for row in analysis.frequencies]
    counts = [row.count for row in analysis.frequencies]
    colors = [
        palette.secondary if row.is_ambiguous else palette.accent
        for row in analysis.frequencies
    ]

    bars = axes.bar(bases, counts, color=colors, width=0.58, linewidth=0)

    # Write the exact count and share above each bar: the eye compares heights
    # well but cannot read precise values off an axis. The share is part of the
    # advertised result, so it belongs on the picture as well as in the table.
    value_labels = [
        f"{row.count}\n{row.percentage:.1f}%" for row in analysis.frequencies
    ]
    axes.bar_label(
        bars,
        labels=value_labels,
        padding=3,
        fontsize=8,
        fontweight="normal",
        color=palette.muted_text,
        fontfamily="DejaVu Sans Mono",
        linespacing=1.3,
    )

    axes.set_title(
        name,
        fontsize=11.5,
        fontweight="normal",
        fontfamily="DejaVu Serif",
        color=palette.text,
        pad=12,
    )
    axes.set_xlabel(
        "Base",
        color=palette.muted_text,
        fontsize=8.5,
        fontfamily="DejaVu Sans Mono",
    )
    axes.set_ylabel(
        "Count (nt)",
        color=palette.muted_text,
        fontsize=8.5,
        fontfamily="DejaVu Sans Mono",
    )

    # Counts are whole numbers, so integer ticks avoid "2.5 nucleotides".
    axes.yaxis.set_major_locator(MaxNLocator(integer=True))
    axes.set_ylim(0, max(counts) * 1.3 if max(counts) > 0 else 1)

    axes.yaxis.grid(True, color=palette.grid, alpha=0.55, linewidth=0.7)
    axes.set_axisbelow(True)
    for side in ("top", "right"):
        axes.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        axes.spines[side].set_color(palette.grid)
        axes.spines[side].set_linewidth(0.8)
    axes.tick_params(colors=palette.muted_text, labelsize=8)
    for label in axes.get_xticklabels() + axes.get_yticklabels():
        label.set_fontfamily("DejaVu Sans Mono")

    # A legend is only useful when both bar types are on screen.
    if analysis.has_ambiguous_bases:
        # Patch handles carry their own colour, so the legend swatches match the
        # bars exactly (empty bar() calls render with surprising colours).
        legend = axes.legend(
            handles=[
                Patch(facecolor=palette.accent, label="Canonical (A, C, G, T)"),
                Patch(facecolor=palette.secondary, label="Ambiguous (IUPAC code)"),
            ],
            loc="upper right",
            frameon=False,
            fontsize=9,
        )
        # Matplotlib's default legend text is black, which disappears on a dark
        # page, so follow the palette.
        for text in legend.get_texts():
            text.set_color(palette.text)

    return figure


__all__ = ["AMBIGUOUS_COLOR", "CANONICAL_COLOR", "build_frequency_bar_chart"]
