"""Parser and representation for BioLuminate-style ``.csmsa`` palettes."""

import re
from dataclasses import dataclass
from pathlib import Path


class PaletteError(ValueError):
    pass


_HEX = re.compile(r"^#[0-9a-fA-F]{6}$")


@dataclass(frozen=True)
class AminoPalette:
    colors: dict[str, str]
    name: str = "Residue type"

    @classmethod
    def parse(cls, text: str, *, name: str = "Residue type"):
        lines = []
        for line_number, raw in enumerate(text.splitlines(), 1):
            line = raw.strip()
            if line and not line.startswith(("# ", ";")):
                lines.append((line_number, line))
        if not lines or lines[0][1].upper() != "AMINO":
            raise PaletteError("palette must start with an AMINO header")
        colors = {}
        for line_number, line in lines[1:]:
            try:
                symbol, color = (part.strip() for part in line.split("=", 1))
            except ValueError:
                raise PaletteError("line %d must be SYMBOL=#RRGGBB" % line_number)
            symbol = symbol.upper()
            if len(symbol) != 1:
                raise PaletteError(
                    "line %d has an invalid residue symbol" % line_number
                )
            if symbol in colors:
                raise PaletteError("line %d repeats residue %s" % (line_number, symbol))
            if not _HEX.match(color):
                raise PaletteError("line %d has an invalid RGB color" % line_number)
            colors[symbol] = color.lower()
        if not colors:
            raise PaletteError("palette contains no residue colors")
        return cls(colors, name)

    @classmethod
    def from_file(cls, path):
        path = Path(path)
        return cls.parse(path.read_text(encoding="utf-8"), name=path.stem)

    def color(self, symbol: str) -> str:
        symbol = (symbol or "*").upper()
        return self.colors.get(symbol, self.colors.get("*", "#ffffff"))

    def to_text(self) -> str:
        return (
            "AMINO\n" + "\n".join("%s=%s" % item for item in self.colors.items()) + "\n"
        )


CDR_COLORS = {
    "CDR1": "#ffe08a",
    "CDR2": "#ffb36b",
    "CDR3": "#e89ad5",
}
