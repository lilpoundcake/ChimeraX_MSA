"""Map table coordinates to the underlying (unwrapped) alignment."""

from dataclasses import dataclass
from itertools import zip_longest


def identity(sequence, reference):
    """Fraction identical across the union of occupied columns, ignoring double gaps."""
    same = total = 0
    for a, b in zip_longest(sequence, reference, fillvalue="-"):
        if a != "-" or b != "-":
            total += 1
            same += a == b
    return 100 * same / total if total else 0


def motif_hits(rows, motif):
    """Yield overlapping hits in row order as ungapped offsets."""
    if not motif:
        return
    for i, row in enumerate(rows):
        start = row.sequence.find(motif)
        while start >= 0:
            yield i, start
            start = row.sequence.find(motif, start + 1)


@dataclass(frozen=True)
class Layout:
    rows: int
    width: int
    capacity: int
    consensus: bool
    wrap: bool
    cdr: bool = False

    @property
    def span(self):
        return min(self.capacity, self.width) if self.wrap else self.width

    @property
    def stride(self):
        return self.rows + self.consensus + self.wrap + self.cdr

    @property
    def height(self):
        return self.stride * ((self.width + self.span - 1) // self.span) if self.span else 0

    def row(self, y):
        # -3 is the optional CDR band, -2 the ruler, -1 consensus.
        offset = y % self.stride
        if self.wrap and offset == 0:
            return -2
        if self.cdr and offset == self.wrap:
            return -3
        return offset - self.consensus - self.wrap - self.cdr

    def column(self, y, x):
        return y // self.stride * self.span + x

    def cell(self, row, column):
        block, x = divmod(column, self.span)
        return block * self.stride + self.consensus + self.wrap + self.cdr + row, x
