"""Pure-Python state and sequence/alignment coordinate mapping."""

import re
from copy import deepcopy
from dataclasses import dataclass, field
from enum import Enum
from typing import Any

VALID_SCHEMES = ("imgt", "kabat", "chothia", "martin")
_AA = re.compile(r"^[A-Z*.-]+$")


class RowSource(str, Enum):
    STRUCTURE = "structure"
    FASTA = "fasta"


@dataclass(frozen=True)
class ResidueAnnotation:
    position: int
    insertion: str = ""
    region: str | None = None

    @property
    def label(self):
        return "%d%s" % (self.position, self.insertion.strip())


@dataclass
class WorkspaceRow:
    row_id: int
    name: str
    sequence: str
    source: RowSource = RowSource.FASTA
    aligned: str = ""
    chain_type: str | None = None
    model_id: str | None = None
    chain_id: str | None = None
    chain: Any = field(default=None, repr=False, compare=False)
    residues: list[Any] = field(default_factory=list, repr=False, compare=False)
    detached: bool = False
    numbering_error: str | None = None
    annotations: dict[str, list[ResidueAnnotation | None]] = field(default_factory=dict)
    highlights: dict[int, str] = field(default_factory=dict)

    def replace_symbol(self, column, symbol):
        self.edit_range(column, column + 1, symbol)

    def edit_range(self, start, stop, text):
        """Replace aligned columns while keeping gap-only edits mapped to the structure."""
        if not 0 <= start <= stop <= len(self.aligned) or (text and not _AA.fullmatch(text)):
            raise ValueError("Enter amino-acid letters, * or gaps.")
        text = text.replace(".", "-")
        aligned = self.aligned[:start] + text + self.aligned[stop:]
        sequence = aligned.replace("-", "")
        if not sequence:
            raise ValueError("A sequence cannot consist entirely of gaps.")
        if sequence != self.sequence:
            first = start - self.aligned.count("-", 0, start)
            end = stop - self.aligned.count("-", 0, stop)
            delta = len(sequence) - len(self.sequence)
            self.highlights = {
                i if i < end else i + delta: color
                for i, color in self.highlights.items()
                if i < first or i >= end or i < end + delta
            }
            self.chain = self.model_id = self.chain_id = self.chain_type = None
            self.residues = []
            self.detached = True
            self.source = RowSource.FASTA
            self.annotations = {}
            self.numbering_error = "Edited; numbering needs refresh"
        self.aligned = aligned
        self.sequence = sequence

    def __post_init__(self):
        self.sequence = normalize_sequence(self.sequence)
        if not self.aligned:
            self.aligned = self.sequence

    def column_to_sequence_index(self, column: int):
        if column < 0 or column >= len(self.aligned) or self.aligned[column] == "-":
            return None
        return column - self.aligned.count("-", 0, column)

    def sequence_index_to_column(self, index: int):
        if index < 0:
            return None
        seen = -1
        for column, char in enumerate(self.aligned):
            if char != "-":
                seen += 1
                if seen == index:
                    return column
        return None

    def annotation_at_column(self, scheme: str, column: int):
        index = self.column_to_sequence_index(column)
        annotations = self.annotations.get(scheme, ())
        return (
            annotations[index]
            if index is not None and index < len(annotations)
            else None
        )

    def residue_at_column(self, column: int):
        index = self.column_to_sequence_index(column)
        return (
            self.residues[index]
            if index is not None and index < len(self.residues)
            else None
        )

    def snapshot(self):
        return {
            "row_id": self.row_id,
            "name": self.name,
            "sequence": self.sequence,
            "source": self.source.value,
            "aligned": self.aligned,
            "chain_type": self.chain_type,
            "model_id": self.model_id,
            "chain_id": self.chain_id,
            "detached": self.detached,
            "numbering_error": self.numbering_error,
            "highlights": list(self.highlights.items()),
            "annotations": {
                scheme: [
                    None
                    if item is None
                    else (item.position, item.insertion, item.region)
                    for item in values
                ]
                for scheme, values in self.annotations.items()
            },
        }

    @classmethod
    def restore(cls, data):
        data = dict(data)
        annotations = data.pop("annotations", {})
        data["highlights"] = dict(data.get("highlights", ()))
        data["source"] = RowSource(data.get("source", "fasta"))
        row = cls(**data)
        row.annotations = {
            scheme: [
                None if item is None else ResidueAnnotation(*item) for item in values
            ]
            for scheme, values in annotations.items()
        }
        return row


def normalize_sequence(sequence: str) -> str:
    sequence = re.sub(r"\s+", "", sequence).upper()
    if not sequence or not _AA.match(sequence):
        raise ValueError(
            "sequence must contain amino-acid letters, gaps, or stop symbols"
        )
    return sequence.replace(".", "-").replace("-", "")


def parse_fasta(text: str):
    records, name, chunks = [], None, []
    for line_number, raw in enumerate(text.splitlines(), 1):
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records.append((name, normalize_sequence("".join(chunks))))
            name, chunks = line[1:].strip(), []
            if not name:
                raise ValueError("empty FASTA name on line %d" % line_number)
        elif name is None:
            raise ValueError(
                "FASTA sequence before first header on line %d" % line_number
            )
        else:
            chunks.append(line)
    if name is not None:
        records.append((name, normalize_sequence("".join(chunks))))
    if not records:
        raise ValueError("no FASTA records found")
    return records


def alignment_fasta(rows, line_width=80):
    """Serialize aligned rows as FASTA without changing gaps or row order."""
    if line_width < 1:
        raise ValueError("FASTA line width must be positive")
    records = []
    for row in rows:
        name = " ".join(str(row.name).splitlines()).strip() or "sequence_%s" % row.row_id
        aligned = row.aligned or row.sequence
        chunks = [
            aligned[offset : offset + line_width]
            for offset in range(0, len(aligned), line_width)
        ]
        records.append(">%s\n%s" % (name, "\n".join(chunks)))
    return "\n".join(records) + ("\n" if records else "")


class AlignmentWorkspace:
    def __init__(self):
        self.rows: list[WorkspaceRow] = []
        self.next_row_id = 1
        self.scheme = "imgt"
        self.color_mode = "residue"
        self.generation = 0

    def add_row(self, name, sequence, *, source=RowSource.FASTA, **kw):
        row = WorkspaceRow(self.next_row_id, name, sequence, source=source, **kw)
        if source == RowSource.STRUCTURE:
            key = (row.model_id, row.chain_id)
            for existing in self.rows:
                if (
                    existing.source == source
                    and (existing.model_id, existing.chain_id) == key
                ):
                    return existing, False
        self.next_row_id += 1
        self.rows.append(row)
        self.generation += 1
        return row, True

    def remove(self, row_ids):
        ids = set(row_ids)
        before = len(self.rows)
        self.rows[:] = [row for row in self.rows if row.row_id not in ids]
        if len(self.rows) != before:
            self.generation += 1

    def copy_rows_from(self, rows):
        """Append independent rows, sharing only the live ChimeraX objects."""
        added = []
        for row in rows:
            clone, created = self.add_row(
                row.name, row.sequence, source=row.source, aligned=row.aligned,
                chain_type=row.chain_type, model_id=row.model_id, chain_id=row.chain_id,
                chain=row.chain, residues=list(row.residues), detached=row.detached,
                numbering_error=row.numbering_error, annotations=deepcopy(row.annotations),
                highlights=row.highlights.copy(),
            )
            if created:
                added.append(clone)
        if added:
            # Keep both alignments' existing columns intact, including manual gap edits.
            width = max(len(row.aligned) for row in self.rows)
            for row in self.rows:
                row.aligned = row.aligned.ljust(width, "-")
        return added

    def duplicate(self, row_ids):
        """Insert detached copies directly after the requested rows."""
        wanted = set(row_ids)
        duplicated = []
        new_rows = []
        for row in self.rows:
            new_rows.append(row)
            if row.row_id not in wanted:
                continue
            copy = WorkspaceRow(
                self.next_row_id,
                "%s copy" % row.name,
                row.sequence,
                source=RowSource.FASTA,
                aligned=row.aligned,
                chain_type=row.chain_type,
                annotations=deepcopy(row.annotations),
                highlights=row.highlights.copy(),
            )
            self.next_row_id += 1
            new_rows.append(copy)
            duplicated.append(copy)
        if duplicated:
            self.rows[:] = new_rows
            self.generation += 1
        return duplicated

    def apply_alignment(self, aligned_by_name, generation=None):
        if generation is not None and generation != self.generation:
            return False
        for row in self.rows:
            aligned = aligned_by_name.get(str(row.row_id))
            if aligned is None or aligned.replace("-", "") != row.sequence:
                raise ValueError("alignment result does not match row %d" % row.row_id)
        for row in self.rows:
            row.aligned = aligned_by_name[str(row.row_id)]
        return True

    def consensus(self):
        from .local_alignment import consensus

        return consensus(row.aligned for row in self.rows)

    def snapshot(self):
        return {
            "version": 1,
            "rows": [row.snapshot() for row in self.rows],
            "next_row_id": self.next_row_id,
            "scheme": self.scheme,
            "color_mode": self.color_mode,
        }

    @classmethod
    def restore(cls, data):
        ws = cls()
        ws.rows = [WorkspaceRow.restore(row) for row in data.get("rows", [])]
        ws.next_row_id = data.get(
            "next_row_id", max([r.row_id for r in ws.rows], default=0) + 1
        )
        ws.scheme = data.get("scheme", "imgt")
        ws.color_mode = data.get("color_mode", "residue")
        return ws
