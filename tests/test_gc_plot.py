"""Tests for the sliding-window GC profile chart (Phase 4).

Like the Phase 3 chart tests, these inspect the Matplotlib figure object
directly (line data, reference line, labels) instead of comparing screenshots.
That keeps them fast and deterministic while still proving the picture matches
the analysis.
"""

from io import BytesIO
from math import isnan

import pytest
from matplotlib.colors import to_rgba
from matplotlib.figure import Figure
from PIL import Image

from src.chart_theme import DARK_THEME
from src.gc_analysis import analyse_gc_content
from src.gc_plot import GC_LINE_COLOR, build_gc_profile_chart


def profile_analysis():
    """Three non-overlapping windows: 100 %, 0 %, 100 % GC."""
    return analyse_gc_content("GGCCATATGGCC", window_size=4, step_size=4)


def test_returns_a_matplotlib_figure():
    figure = build_gc_profile_chart(profile_analysis())

    assert isinstance(figure, Figure)
    assert len(figure.axes) == 1


def test_x_axis_holds_window_start_positions():
    axes = build_gc_profile_chart(profile_analysis()).axes[0]

    assert list(axes.lines[0].get_xdata()) == [0, 4, 8]


def test_y_axis_holds_window_percentages():
    axes = build_gc_profile_chart(profile_analysis()).axes[0]

    assert list(axes.lines[0].get_ydata()) == [100.0, 0.0, 100.0]


def test_line_uses_the_seqsense_accent_colour():
    axes = build_gc_profile_chart(profile_analysis()).axes[0]

    assert axes.lines[0].get_color() == GC_LINE_COLOR


def test_undefined_window_becomes_a_gap_not_a_zero():
    analysis = analyse_gc_content("NNNNGCGC", window_size=4, step_size=4)
    values = build_gc_profile_chart(analysis).axes[0].lines[0].get_ydata()

    assert isnan(values[0])
    assert values[1] == 100.0


def test_overall_gc_is_drawn_as_a_reference_line():
    analysis = analyse_gc_content("GGCCATATGGCC", window_size=4, step_size=4)
    axes = build_gc_profile_chart(analysis).axes[0]

    reference_lines = [line for line in axes.lines if line.get_linestyle() == "--"]
    assert len(reference_lines) == 1
    assert all(value == pytest.approx(analysis.gc_percentage) for value in reference_lines[0].get_ydata())


def test_legend_names_both_series():
    # Eight of the twelve nucleotides are G or C, so the overall line is 66.7 %.
    legend = build_gc_profile_chart(profile_analysis()).axes[0].get_legend()

    assert [text.get_text() for text in legend.get_texts()] == [
        "Window GC",
        "Overall GC (66.7 %)",
    ]


def test_no_reference_line_when_overall_gc_is_undefined():
    analysis = analyse_gc_content("NNNN", window_size=2, step_size=2)
    axes = build_gc_profile_chart(analysis).axes[0]

    assert [line for line in axes.lines if line.get_linestyle() == "--"] == []


def test_all_undefined_windows_are_labelled_in_the_plot():
    analysis = analyse_gc_content("NNNNNN", window_size=3, step_size=3)
    axes = build_gc_profile_chart(analysis).axes[0]

    assert any("canonical" in text.get_text() for text in axes.texts)


def test_requires_a_window_analysis():
    analysis = analyse_gc_content("ACGTACGT")

    with pytest.raises(ValueError, match="window_size"):
        build_gc_profile_chart(analysis)


def test_default_title_describes_the_window_settings():
    axes = build_gc_profile_chart(profile_analysis()).axes[0]

    assert axes.get_title() == "GC content (window 4 nt, step 4 nt)"


def test_custom_title_is_used():
    figure = build_gc_profile_chart(profile_analysis(), title="seqsense_example GC")

    assert figure.axes[0].get_title() == "seqsense_example GC"


def test_axis_labels_name_position_and_percentage():
    axes = build_gc_profile_chart(profile_analysis()).axes[0]

    assert axes.get_xlabel() == "Window start position (0-based, nt)"
    assert axes.get_ylabel() == "GC content (%)"


def test_y_axis_is_fixed_to_the_full_percentage_range():
    axes = build_gc_profile_chart(profile_analysis()).axes[0]

    assert axes.get_ylim() == (0, 100)
    assert list(axes.get_yticks()) == [0, 20, 40, 60, 80, 100]


def test_x_ticks_are_whole_nucleotide_positions():
    axes = build_gc_profile_chart(profile_analysis()).axes[0]

    assert all(float(tick).is_integer() for tick in axes.get_xticks())


def test_single_window_can_be_plotted():
    analysis = analyse_gc_content("GGCC", window_size=4, step_size=1)
    axes = build_gc_profile_chart(analysis).axes[0]

    assert list(axes.lines[0].get_xdata()) == [0]
    assert list(axes.lines[0].get_ydata()) == [100.0]
    # One window must not produce fractional tick labels like -0.045.
    assert list(axes.get_xticks()) == [0]


def test_figure_can_be_rendered_to_png():
    # Proves the Agg canvas works, which is what st.pyplot() and Phase 8 image
    # export rely on.
    figure = build_gc_profile_chart(profile_analysis())
    buffer = BytesIO()

    figure.savefig(buffer, format="png")

    assert buffer.getvalue().startswith(b"\x89PNG\r\n\x1a\n")
    assert len(buffer.getvalue()) > 1000


def test_dark_theme_uses_the_dark_palette():
    figure = build_gc_profile_chart(profile_analysis(), theme="dark")
    axes = figure.axes[0]

    assert to_rgba(axes.lines[0].get_color()) == to_rgba(DARK_THEME.accent)
    reference = [line for line in axes.lines if line.get_linestyle() == "--"][0]
    assert to_rgba(reference.get_color()) == to_rgba(DARK_THEME.secondary)
    assert to_rgba(axes.title.get_color()) == to_rgba(DARK_THEME.text)


def test_light_theme_is_still_the_default():
    default = build_gc_profile_chart(profile_analysis())
    explicit = build_gc_profile_chart(profile_analysis(), theme="light")

    assert (
        default.axes[0].lines[0].get_color()
        == explicit.axes[0].lines[0].get_color()
        == GC_LINE_COLOR
    )


def test_figure_background_is_transparent_so_the_page_shows_through():
    # This is what removes the white chart card on a dark page.
    figure = build_gc_profile_chart(profile_analysis())

    assert figure.patch.get_alpha() == 0
    assert figure.axes[0].patch.get_alpha() == 0


def test_rendered_png_keeps_the_transparent_background():
    figure = build_gc_profile_chart(profile_analysis(), theme="dark")
    buffer = BytesIO()
    figure.savefig(buffer, format="png")
    image = Image.open(BytesIO(buffer.getvalue())).convert("RGBA")

    assert image.getpixel((1, 1))[3] == 0


def test_dark_legend_text_follows_the_palette():
    legend = build_gc_profile_chart(profile_analysis(), theme="dark").axes[0].get_legend()

    assert all(
        to_rgba(text.get_color()) == to_rgba(DARK_THEME.text)
        for text in legend.get_texts()
    )


def test_unknown_theme_is_rejected():
    with pytest.raises(ValueError, match="sepia"):
        build_gc_profile_chart(profile_analysis(), theme="sepia")
