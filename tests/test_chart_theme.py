"""Tests for the shared chart palettes used by both Matplotlib charts."""

import pytest

from src.chart_theme import DARK_THEME, LIGHT_THEME, THEMES, get_theme


def perceived_brightness(hex_color: str) -> float:
    """Rough 0-255 brightness of an ``#rrggbb`` colour.

    Uses the common weighting that matches how the eye perceives red, green and
    blue. It is enough to prove that the dark theme's ink is light and the light
    theme's ink is dark.
    """
    red, green, blue = (
        int(hex_color[index : index + 2], 16) for index in (1, 3, 5)
    )
    return (red * 299 + green * 587 + blue * 114) / 1000


def test_both_themes_are_registered():
    assert set(THEMES) == {"light", "dark"}


def test_get_theme_returns_the_registered_object():
    assert get_theme("light") is LIGHT_THEME
    assert get_theme("dark") is DARK_THEME


def test_theme_names_match_their_keys():
    for name, theme in THEMES.items():
        assert theme.name == name


def test_unknown_theme_lists_the_valid_options():
    with pytest.raises(ValueError, match="dark, light"):
        get_theme("sepia")


def test_dark_theme_ink_is_light_and_light_theme_ink_is_dark():
    assert perceived_brightness(DARK_THEME.text) > 200
    assert perceived_brightness(LIGHT_THEME.text) < 80
    assert perceived_brightness(DARK_THEME.muted_text) > 140
    assert perceived_brightness(LIGHT_THEME.muted_text) < 130


def test_dark_theme_lightens_the_accent_for_contrast():
    assert DARK_THEME.accent != LIGHT_THEME.accent
    assert perceived_brightness(DARK_THEME.accent) > perceived_brightness(LIGHT_THEME.accent)


def test_every_theme_defines_every_colour():
    for theme in THEMES.values():
        for value in (theme.text, theme.muted_text, theme.grid, theme.accent, theme.secondary):
            assert value.startswith("#") and len(value) == 7
