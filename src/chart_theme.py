"""Colour palettes shared by SeqSense's Matplotlib charts.

Why this module exists
----------------------
The charts and the page must look like one designed object. A figure drawn with
its own guessed colours produces either dark ink on a dark page or, more
visibly, a hard white chart card on a warm paper background. Each chart needs
the same answer to that problem, so the palettes live here instead of being
duplicated in every plotting module.

How theming works
-----------------
A ``ChartTheme`` holds only the colours a chart has to choose for itself: text,
muted text (ticks and secondary labels), grid lines, the accent used for the
data, a secondary colour (ambiguous bars, reference lines), a contrasting
accent for reverse-strand ORFs, and the tint used for non-ORF track regions.

Streamlit is locked to the light palette in ``.streamlit/config.toml`` and
``app.py`` passes ``theme="light"`` to every chart. The dark palette remains
available for direct Python callers, but the application no longer switches
between the two.

The figure and axes backgrounds are deliberately **transparent**, not filled
with a guessed background colour. Transparent patches let the page's
``#F5F2E9`` paper show through, so a chart sits directly on the page instead of
drawing a rectangular card edge. PNG exports therefore have an alpha channel;
flatten them with ``figure.savefig(path, facecolor="white")`` when an opaque
image is wanted.

Light is the default so the chart functions stay usable outside Streamlit.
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
    reverse_accent: str
    non_orf: str


#: The SeqSense light palette: dark botanical ink, warm paper and a restrained
#: sage accent. These values mirror app.py's CSS custom properties.
LIGHT_THEME = ChartTheme(
    name="light",
    text="#19251D",
    muted_text="#667267",
    grid="#C9CEC1",
    accent="#536C56",
    secondary="#8A9384",
    reverse_accent="#A8553F",
    non_orf="#E5E1D7",
)

#: A dark palette kept for direct callers and the plotting unit tests. The
#: accent is lightened so the same sage keeps enough contrast against a dark
#: background.
DARK_THEME = ChartTheme(
    name="dark",
    text="#E6EEE9",
    muted_text="#9FB0A8",
    grid="#2C3B35",
    accent="#5FD3BE",
    secondary="#93A59C",
    reverse_accent="#E0A458",
    non_orf="#26332C",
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
