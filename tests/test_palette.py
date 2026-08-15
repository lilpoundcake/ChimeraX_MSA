import pytest

from src.palette import AminoPalette, PaletteError


def test_supplied_palette_parses_and_has_expected_classes():
    palette = AminoPalette.from_file("Custom color scheme.csmsa")
    assert palette.color("D") == "#e97874"
    assert palette.color("K") == "#5296f7"
    assert palette.color("?") == "#ffffff"
    assert AminoPalette.parse(palette.to_text()).colors == palette.colors


@pytest.mark.parametrize(
    "text",
    [
        "A=#ffffff\n",
        "AMINO\nAA=#ffffff\n",
        "AMINO\nA=red\n",
        "AMINO\nA=#ffffff\nA=#000000\n",
    ],
)
def test_invalid_palettes_are_rejected(text):
    with pytest.raises(PaletteError):
        AminoPalette.parse(text)
