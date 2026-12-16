import pytest

from src.workspace import AlignmentWorkspace, RowSource, alignment_fasta, parse_fasta


def test_gap_coordinate_mapping_and_structure_residue_mapping():
    residues = [object(), object(), object(), object()]
    workspace = AlignmentWorkspace()
    row, added = workspace.add_row(
        "model/A",
        "ACDE",
        source=RowSource.STRUCTURE,
        model_id="1",
        chain_id="A",
        residues=residues,
    )
    assert added
    workspace.apply_alignment({str(row.row_id): "A-CD-E"})
    assert [row.column_to_sequence_index(i) for i in range(6)] == [
        0,
        None,
        1,
        2,
        None,
        3,
    ]
    assert [row.sequence_index_to_column(i) for i in range(4)] == [0, 2, 3, 5]
    assert row.residue_at_column(2) is residues[1]


def test_duplicate_structure_chain_is_not_added_twice():
    workspace = AlignmentWorkspace()
    _, first = workspace.add_row(
        "one", "AC", source=RowSource.STRUCTURE, model_id="1", chain_id="A"
    )
    _, second = workspace.add_row(
        "one again", "AC", source=RowSource.STRUCTURE, model_id="1", chain_id="A"
    )
    assert first is True and second is False
    assert len(workspace.rows) == 1


def test_duplicate_rows_are_inserted_in_place_as_independent_fasta_rows():
    workspace = AlignmentWorkspace()
    first, _ = workspace.add_row("first", "AC")
    second, _ = workspace.add_row("second", "DE")
    first.aligned = "A-C"
    copies = workspace.duplicate([first.row_id, second.row_id])
    assert [row.name for row in workspace.rows] == [
        "first", "first copy", "second", "second copy"
    ]
    assert [row.aligned for row in copies] == ["A-C", "DE"]
    assert all(row.source == RowSource.FASTA for row in copies)
    copies[0].aligned = "AC-"
    assert first.aligned == "A-C"


def test_stale_alignment_result_is_ignored_and_bad_result_is_rejected():
    workspace = AlignmentWorkspace()
    row, _ = workspace.add_row("one", "AC")
    old_generation = workspace.generation
    workspace.add_row("two", "AD")
    assert workspace.apply_alignment({str(row.row_id): "A-C"}, old_generation) is False
    with pytest.raises(ValueError):
        workspace.apply_alignment({"1": "A-X", "2": "A-D"})


def test_fasta_and_snapshot_round_trip():
    records = parse_fasta(">heavy\nEV QL\n>light\nDI.Q\n")
    assert records == [("heavy", "EVQL"), ("light", "DIQ")]
    workspace = AlignmentWorkspace()
    for name, sequence in records:
        workspace.add_row(name, sequence)
    workspace.scheme = "martin"
    restored = AlignmentWorkspace.restore(workspace.snapshot())
    assert [row.sequence for row in restored.rows] == ["EVQL", "DIQ"]
    assert restored.scheme == "martin"


def test_workspace_consensus_uses_current_alignment():
    workspace = AlignmentWorkspace()
    first, _ = workspace.add_row("one", "ACD")
    second, _ = workspace.add_row("two", "ATD")
    workspace.apply_alignment({str(first.row_id): "A-CD", str(second.row_id): "AT-D"})
    assert workspace.consensus() == "ATCD"


def test_alignment_fasta_preserves_gaps_order_and_wraps_lines():
    workspace = AlignmentWorkspace()
    first, _ = workspace.add_row("heavy", "ACDE")
    second, _ = workspace.add_row("light\nchain", "FGHI")
    workspace.apply_alignment({str(first.row_id): "A-CDE", str(second.row_id): "FG-HI"})
    assert alignment_fasta(workspace.rows, line_width=3) == (
        ">heavy\nA-C\nDE\n>light chain\nFG-\nHI\n"
    )
