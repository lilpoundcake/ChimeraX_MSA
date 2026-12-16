import sys
from types import SimpleNamespace
from unittest.mock import Mock

import pytest

from src.structural import structure_alignment
from src.workspace import AlignmentWorkspace


def test_structure_fit_and_rollback(monkeypatch):
    ws = AlignmentWorkspace()
    ref, _ = ws.add_row("ref", "AC", chain=Mock(deleted=False))
    mobile, _ = ws.add_row("mobile", "ABC", chain=Mock(deleted=False))
    model = mobile.chain.structure
    model.scene_position = "initial"

    def fit(session, atoms, to, **kwargs):
        assert to is ref.chain.existing_residues.atoms
        model.scene_position = "fitted"
        return [{}]

    engine = Mock(return_value=[SimpleNamespace(characters=s) for s in ("A-C", "ABC")])
    monkeypatch.setitem(sys.modules, "chimerax.match_maker.match", SimpleNamespace(cmd_match=fit))
    monkeypatch.setitem(sys.modules, "chimerax.match_align.make_alignment",
                        SimpleNamespace(match_to_align=engine))
    assert structure_alignment(None, ws.rows, ref, fit=False) == {"1": "A-C", "2": "ABC"}
    assert model.scene_position == "initial"
    engine.side_effect = ValueError("no aligned residues")
    with pytest.raises(ValueError, match="no aligned residues"):
        structure_alignment(None, ws.rows, ref, fit=True)
    assert model.scene_position == "initial"
    engine.side_effect = None
    structure_alignment(None, ws.rows, ref, fit=True)
    assert model.scene_position == "fitted"
