"""Tests for the six-frame ORF map.

The chart is presentation, but its geometry carries meaning: an ORF must sit at
its real position, and its arrow must point from the 5' end to the 3' end. These
tests check those properties, the six-frame layout, and the empty-result case.
"""

import pytest
from matplotlib.figure import Figure
from matplotlib.patches import FancyArrowPatch

from src.orf_analysis import detect_orfs
from src.orf_plot import build_orf_map_chart

# AAA | ATG AAA TAA | CCC -> one ORF at positions 4..12 on the forward strand.
FORWARD_ORF_SEQUENCE = "AAAATGAAATAACCC"
# Reverse complement of ATGAAATAA appears at input positions 5..13.
REVERSE_ORF_SEQUENCE = "CGCGTTATTTCATATATAT"
# One ORF in each forward frame.
THREE_FRAME_SEQUENCE = "ATGAAATAAC" * 3


def arrows_in(axes) -> list[FancyArrowPatch]:
    """Return the ORF arrows drawn on one frame track."""
    return [
        patch for patch in axes.patches if isinstance(patch, FancyArrowPatch)
    ]


class TestLayout:
    """The figure always shows all six reading frames."""

    def test_six_tracks_in_strand_order(self) -> None:
        figure = build_orf_map_chart(detect_orfs(FORWARD_ORF_SEQUENCE))

        assert isinstance(figure, Figure)
        assert len(figure.axes) == 6
        row_labels = [axes.texts[-1].get_text() for axes in figure.axes]
        assert row_labels == ["+1", "+2", "+3", "-1", "-2", "-3"]

    def test_x_axis_covers_the_whole_input_sequence(self) -> None:
        figure = build_orf_map_chart(detect_orfs(FORWARD_ORF_SEQUENCE))

        assert figure.axes[-1].get_xlim() == (0.5, 15.5)
        assert "1-based" in figure.axes[-1].get_xlabel()

    def test_title_can_be_supplied(self) -> None:
        figure = build_orf_map_chart(
            detect_orfs(FORWARD_ORF_SEQUENCE),
            title="demo — six-frame ORF map",
        )

        assert figure._suptitle.get_text() == "demo — six-frame ORF map"

    def test_transparent_background_for_both_themes(self) -> None:
        for theme in ("light", "dark"):
            figure = build_orf_map_chart(
                detect_orfs(FORWARD_ORF_SEQUENCE), theme=theme
            )

            assert figure.patch.get_alpha() == 0
            assert all(axes.patch.get_alpha() == 0 for axes in figure.axes)

    def test_unknown_theme_raises(self) -> None:
        with pytest.raises(ValueError, match="Unknown chart theme"):
            build_orf_map_chart(detect_orfs(FORWARD_ORF_SEQUENCE), theme="sepia")


class TestOrfPlacement:
    """Each ORF arrow sits on its own frame and points 5' to 3'."""

    def test_forward_orf_is_placed_on_the_plus_one_track(self) -> None:
        figure = build_orf_map_chart(detect_orfs(FORWARD_ORF_SEQUENCE))

        assert len(arrows_in(figure.axes[0])) == 1
        assert all(not arrows_in(axes) for axes in figure.axes[1:])

        arrow = arrows_in(figure.axes[0])[0]
        start, stop = arrow._posA_posB
        assert start == (4, 0.5)
        assert stop == (12, 0.5)
        # Tail at the 5' end on the left, head at the 3' end on the right.
        assert start[0] < stop[0]

        labels = [text.get_text() for text in figure.axes[0].texts]
        assert "ORF+1.1" in labels

    def test_reverse_orf_is_placed_on_the_minus_one_track_and_points_left(
        self,
    ) -> None:
        figure = build_orf_map_chart(detect_orfs(REVERSE_ORF_SEQUENCE))

        assert len(arrows_in(figure.axes[3])) == 1
        assert all(not arrows_in(axes) for axes in figure.axes[:3])

        arrow = arrows_in(figure.axes[3])[0]
        five_prime, three_prime = arrow._posA_posB
        assert five_prime == (13, 0.5)
        assert three_prime == (5, 0.5)
        assert five_prime[0] > three_prime[0]

    def test_orfs_in_three_frames_appear_on_three_tracks(self) -> None:
        figure = build_orf_map_chart(detect_orfs(THREE_FRAME_SEQUENCE))

        assert [len(arrows_in(axes)) for axes in figure.axes[:3]] == [1, 1, 1]
        assert all(not arrows_in(axes) for axes in figure.axes[3:])


class TestNoOrfs:
    """An empty analysis still proves that all six frames were searched."""

    def test_empty_tracks_and_an_explanation(self) -> None:
        figure = build_orf_map_chart(detect_orfs("AAACCCGGG"))

        assert len(figure.axes) == 6
        assert all(not arrows_in(axes) for axes in figure.axes)
        notes = " ".join(
            text.get_text()
            for axes in figure.axes
            for text in axes.texts
        )
        assert "No complete ORFs found" in notes
