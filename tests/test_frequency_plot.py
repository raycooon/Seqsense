"""Tests for the nucleotide frequency bar chart (Phase 3).

These tests inspect the Matplotlib figure object directly (bars, labels,
legend) instead of taking screenshots. That keeps them fast and deterministic
while still checking that the picture reflects the data.
"""

from io import BytesIO

import pytest
from matplotlib.colors import to_rgba
from matplotlib.figure import Figure
from PIL import Image

from src.chart_theme import DARK_THEME
from src.frequency_plot import (
    AMBIGUOUS_COLOR,
    CANONICAL_COLOR,
    build_frequency_bar_chart,
)
from src.nucleotide_analysis import analyse_nucleotide_frequency


def bar_heights(figure: Figure) -> list[float]:
    """Heights of the drawn bars, in x-axis order."""
    return [bar.get_height() for bar in figure.axes[0].patches]


def test_returns_a_matplotlib_figure():
    figure = build_frequency_bar_chart(analyse_nucleotide_frequency("ATGC"))

    assert isinstance(figure, Figure)


def test_figure_has_one_axes():
    figure = build_frequency_bar_chart(analyse_nucleotide_frequency("ATGC"))

    assert len(figure.axes) == 1


def test_one_bar_per_canonical_base():
    figure = build_frequency_bar_chart(analyse_nucleotide_frequency("ATGC"))

    assert len(figure.axes[0].patches) == 4


def test_bar_heights_match_counts():
    figure = build_frequency_bar_chart(analyse_nucleotide_frequency("AAAACCCCGGGGTTTT"))

    assert bar_heights(figure) == [4, 4, 4, 4]


def test_bar_order_matches_analysis_order():
    figure = build_frequency_bar_chart(analyse_nucleotide_frequency("AAAAT"))
    axes = figure.axes[0]

    labels = [tick.get_text() for tick in axes.get_xticklabels()]
    assert labels == ["A", "T", "G", "C"]
    assert bar_heights(figure) == [4, 1, 0, 0]


def test_ambiguous_base_gets_its_own_bar():
    figure = build_frequency_bar_chart(analyse_nucleotide_frequency("ATGCNN"))

    assert len(figure.axes[0].patches) == 5
    assert [tick.get_text() for tick in figure.axes[0].get_xticklabels()] == [
        "A",
        "T",
        "G",
        "C",
        "N",
    ]


def test_canonical_and_ambiguous_bars_use_different_colors():
    figure = build_frequency_bar_chart(analyse_nucleotide_frequency("ATGCNN"))
    colors = [bar.get_facecolor() for bar in figure.axes[0].patches]

    assert colors[:4] == [to_rgba(CANONICAL_COLOR)] * 4
    assert colors[4] == to_rgba(AMBIGUOUS_COLOR)


def test_zero_count_base_is_still_drawn():
    # Seeing a zero-height C bar is clearer than C silently disappearing.
    figure = build_frequency_bar_chart(analyse_nucleotide_frequency("AAA"))

    assert bar_heights(figure) == [3, 0, 0, 0]


def test_default_title_reports_length():
    figure = build_frequency_bar_chart(analyse_nucleotide_frequency("ATGCATGC"))

    assert figure.axes[0].get_title() == "Nucleotide frequency (8 nt)"


def test_custom_title_is_used():
    figure = build_frequency_bar_chart(
        analyse_nucleotide_frequency("ATGC"), title="seqsense_example frequency"
    )

    assert figure.axes[0].get_title() == "seqsense_example frequency"


def test_axis_labels_describe_the_data():
    axes = build_frequency_bar_chart(analyse_nucleotide_frequency("ATGC")).axes[0]

    assert axes.get_xlabel() == "Base"
    assert axes.get_ylabel() == "Count (nt)"


def test_legend_appears_only_when_ambiguity_is_present():
    plain = build_frequency_bar_chart(analyse_nucleotide_frequency("ATGC"))
    ambiguous = build_frequency_bar_chart(analyse_nucleotide_frequency("ATGCN"))

    assert plain.axes[0].get_legend() is None
    assert ambiguous.axes[0].get_legend() is not None


def test_legend_swatches_match_bar_colors():
    legend = build_frequency_bar_chart(
        analyse_nucleotide_frequency("ATGCN")
    ).axes[0].get_legend()

    assert [text.get_text() for text in legend.get_texts()] == [
        "Canonical (A, C, G, T)",
        "Ambiguous (IUPAC code)",
    ]
    assert [patch.get_facecolor() for patch in legend.get_patches()] == [
        to_rgba(CANONICAL_COLOR),
        to_rgba(AMBIGUOUS_COLOR),
    ]


def test_figure_can_be_rendered_to_png():
    # Proves the Agg canvas attached inside the module actually works, which is
    # what st.pyplot() and Phase 8 image export depend on.
    figure = build_frequency_bar_chart(analyse_nucleotide_frequency("ATGCNN"))
    buffer = BytesIO()

    figure.savefig(buffer, format="png")

    assert buffer.getvalue().startswith(b"\x89PNG\r\n\x1a\n")
    assert len(buffer.getvalue()) > 1000


def test_axis_has_vertical_headroom_for_labels():
    figure = build_frequency_bar_chart(analyse_nucleotide_frequency("AAAA"))

    assert figure.axes[0].get_ylim()[1] > 4


@pytest.mark.parametrize("sequence", ["ATGC", "NNNN", "ATGCNNATGCNN"])
def test_chart_handles_edge_case_sequences(sequence):
    figure = build_frequency_bar_chart(analyse_nucleotide_frequency(sequence))

    assert isinstance(figure, Figure)
    assert len(figure.axes[0].patches) >= 4


def test_dark_theme_uses_the_dark_palette():
    figure = build_frequency_bar_chart(
        analyse_nucleotide_frequency("ATGCN"), theme="dark"
    )
    axes = figure.axes[0]

    assert [bar.get_facecolor() for bar in axes.patches[:4]] == [
        to_rgba(DARK_THEME.accent)
    ] * 4
    assert axes.patches[4].get_facecolor() == to_rgba(DARK_THEME.secondary)
    assert to_rgba(axes.title.get_color()) == to_rgba(DARK_THEME.text)


def test_light_theme_is_still_the_default():
    default = build_frequency_bar_chart(analyse_nucleotide_frequency("ATGC"))
    explicit = build_frequency_bar_chart(
        analyse_nucleotide_frequency("ATGC"), theme="light"
    )

    assert (
        default.axes[0].patches[0].get_facecolor()
        == explicit.axes[0].patches[0].get_facecolor()
    )


def test_figure_background_is_transparent_so_the_page_shows_through():
    # This is what removes the white chart card on a dark page.
    figure = build_frequency_bar_chart(analyse_nucleotide_frequency("ATGC"))

    assert figure.patch.get_alpha() == 0
    assert figure.axes[0].patch.get_alpha() == 0


def test_rendered_png_keeps_the_transparent_background():
    figure = build_frequency_bar_chart(analyse_nucleotide_frequency("ATGCN"))
    buffer = BytesIO()
    figure.savefig(buffer, format="png")
    image = Image.open(BytesIO(buffer.getvalue())).convert("RGBA")

    assert image.getpixel((1, 1))[3] == 0


def test_dark_legend_text_follows_the_palette():
    legend = build_frequency_bar_chart(
        analyse_nucleotide_frequency("ATGCN"), theme="dark"
    ).axes[0].get_legend()

    assert all(
        to_rgba(text.get_color()) == to_rgba(DARK_THEME.text)
        for text in legend.get_texts()
    )


def test_unknown_theme_is_rejected():
    with pytest.raises(ValueError, match="sepia"):
        build_frequency_bar_chart(analyse_nucleotide_frequency("ATGC"), theme="sepia")
