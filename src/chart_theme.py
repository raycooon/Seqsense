"""Colour palettes shared by SeqSense's Matplotlib charts.

Why this module exists
----------------------
The charts are embedded in a page that can be shown in a light or a dark theme,
and Streamlit lets the reader switch between them. A figure drawn with one fixed
palette therefore produces either dark text on a dark page or, more visibly, a
hard white chart card on a near-black page. Both charts need the same answer to
that problem, so the palettes live here instead of being duplicated.

How theming works
-----------------
A ``ChartTheme`` holds only the colours a chart has to choose for itself: text,
muted text (ticks and secondary labels), grid lines, the accent used for the
data, and a secondary colour (ambiguous bars, reference lines).

The figure and axes backgrounds are deliberately **transparent**, not filled
with a guessed background colour. Streamlit's background can be any colour the
user configures, and a chart that draws its own background would always show a
rectangular card edge when it does not match exactly. Transparent patches let
the page background show through, so the chart sits directly on the page in
every theme. PNG exports therefore have an alpha channel; flatten them with
``figure.savefig(path, facecolor="white")`` when an opaque image is wanted.

Light is the default so the chart functions stay usable outside Streamlit and
keep their previous appearance.
"""

from dataclasses import dataclass


@dataclass(frozen=True)
class ChartTheme:
    """Colours one chart needs, for a single light or dark theme."""

    name: str
    text: str
    muted_text: str
    grid: str
    accent: str
    secondary: str


#: Colours for a white page: dark ink on a light background.
LIGHT_THEME = ChartTheme(
    name="light",
    text="#1F2A33",
    muted_text="#5A6673",
    grid="#C9D1DA",
    accent="#2E7D6F",
    secondary="#8A94A0",
)

#: Colours for Streamlit's dark page. The accent is lightened so the same teal
#: keeps enough contrast against a near-black background.
DARK_THEME = ChartTheme(
    name="dark",
    text="#F0F2F6",
    muted_text="#A3ACB9",
    grid="#3B4552",
    accent="#57C4B2",
    secondary="#9AA5B1",
)

THEMES = {"light": LIGHT_THEME, "dark": DARK_THEME}


def get_theme(name: str) -> ChartTheme:
    """Return the theme called ``name``.

    Raises ``ValueError`` for an unknown name so a typo in the interface fails
    loudly instead of silently falling back to the light palette.
    """
    try:
        return THEMES[name]
    except KeyError:
        raise ValueError(
            f"Unknown chart theme {name!r}. Choose one of: "
            f"{', '.join(sorted(THEMES))}."
        ) from None


__all__ = ["DARK_THEME", "LIGHT_THEME", "THEMES", "ChartTheme", "get_theme"]
