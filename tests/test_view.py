"""Exercise the actual Qt table without starting a ChimeraX session."""

import sys
from types import SimpleNamespace
from unittest.mock import Mock

import pytest

from src.palette import CDR_COLORS
from src.workspace import AlignmentWorkspace, ResidueAnnotation


@pytest.fixture
def qt_host(monkeypatch):
    monkeypatch.setenv("QT_QPA_PLATFORM", "offscreen")
    qt = pytest.importorskip("PySide6")
    from PySide6 import QtCore, QtGui, QtWidgets

    monkeypatch.setitem(sys.modules, "Qt", qt)
    for module in (QtCore, QtGui, QtWidgets):
        monkeypatch.setitem(sys.modules, "Qt." + module.__name__.split(".")[-1], module)
    class ToolInstance:
        def __init__(self, session, name):
            self.session = session

    monkeypatch.setitem(sys.modules, "chimerax.core.tools", SimpleNamespace(ToolInstance=ToolInstance))
    from src.tool import AntibodyMSATool

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    host = QtWidgets.QMainWindow()
    host_file = host.menuBar().addMenu("File")
    window = QtWidgets.QWidget()
    host.setCentralWidget(window)
    ui = SimpleNamespace(MainToolWindow=lambda *a, **kw: Mock(ui_area=window))
    monkeypatch.setitem(sys.modules, "chimerax.ui", ui)
    monkeypatch.setattr(AntibodyMSATool, "_install_handlers", lambda self: None)
    yield app, host, host_file, window
    host.close()


def test_alignment_tabs(qt_host, monkeypatch):
    from PySide6 import QtWidgets
    from src.tool import AntibodyMSATool
    from src.cmd import abmsa_scale

    app, host, _, _ = qt_host
    session = Mock()
    owner = AntibodyMSATool(session, "Antibody MSA")
    session.tools.list.return_value = [owner]
    host.show()
    app.processEvents()
    first = owner.active_view
    row, _ = first.workspace.add_row("first", "ACDE")
    row.highlights[0] = "#123456"
    first._refresh()
    owner.tabs.cornerWidget().click()
    blank = owner.active_view
    assert blank is not first and not blank.workspace.rows
    abmsa_scale(session, 22)
    assert blank.column_width == 22 and first.column_width == 15
    owner.close_tab(1)
    assert blank.closed and owner.active_view is first
    duplicate = owner.duplicate_tab()
    duplicate.clear_highlights()
    assert row.highlights == {0: "#123456"}
    duplicate.wrap_checkbox.setChecked(False)
    owner.tabs.setTabText(1, "Comparison")
    owner.tabs.tabBar().moveTab(1, 0)
    state = owner.take_snapshot(session, None)
    assert state["active_tab"] == 0
    assert [page["title"] for page in state["tabs"]] == ["Comparison", "View 1"]
    assert not state["tabs"][0]["wrap"] and state["tabs"][1]["wrap"]

    def restore(snapshot):
        area = QtWidgets.QWidget()
        monkeypatch.setattr(sys.modules["chimerax.ui"], "MainToolWindow",
                            lambda *a, **kw: Mock(ui_area=area))
        return AntibodyMSATool.restore_snapshot(Mock(), snapshot)

    restored = restore(state)
    assert restored.tabs.count() == 2 and not restored.active_view.wrap_checkbox.isChecked()
    restored.tabs.setCurrentIndex(1)
    assert restored.active_view.workspace.rows[0].highlights == row.highlights
    legacy = restore(first.snapshot())
    assert legacy.tabs.count() == 1 and legacy.active_view.workspace.rows[0].sequence == "ACDE"


def test_tab_switch_preserves_independent_selections(qt_host, monkeypatch):
    from src.tool import AntibodyMSATool

    app, host, _, _ = qt_host
    session = Mock()
    owner = AntibodyMSATool(session, "Antibody MSA")
    host.show()
    first = owner.active_view
    first.workspace.add_row("first", "A-C", aligned="A-C")
    first._refresh()
    first.table.setCurrentIndex(first.table_model.residue_index(0, 1))
    second = owner.new_tab()
    residue = Mock(deleted=False)
    second.workspace.add_row("second", "DEF", residues=[residue, None, None])
    second._refresh()
    second.table.setCurrentIndex(second.table_model.residue_index(0, 0))
    session.selection.clear.reset_mock()
    atomic = SimpleNamespace(selected_residues=lambda session: [residue])
    monkeypatch.setitem(sys.modules, "chimerax.atomic", atomic)
    owner.tabs.setCurrentIndex(0)
    owner._structure_selection_changed()
    app.processEvents()
    assert first.selected_sequence_text() == "-"
    owner.tabs.setCurrentIndex(1)
    app.processEvents()
    assert second.selected_sequence_text() == "D"
    session.selection.clear.assert_not_called()
    residue.atoms.selecteds.any.return_value = False
    owner._structure_selection_changed()
    assert not second.selected_sequence_text()
    assert first.selected_sequence_text() == "-"


def test_copy_sequences_context_menu(qt_host):
    from src.tool import AntibodyMSATool
    from src.workspace import RowSource

    app, host, _, _ = qt_host
    owner = AntibodyMSATool(Mock(), "Antibody MSA")
    source = owner.active_view
    chain = object()
    first, _ = source.workspace.add_row(
        "first", "AC", aligned="A-C", source=RowSource.STRUCTURE,
        chain=chain, model_id="1", chain_id="A",
    )
    first.highlights[0] = "#123456"
    source.workspace.add_row("skip", "AAA")
    last, _ = source.workspace.add_row("last", "DEF")
    source._refresh()
    source.reference_combo.setCurrentIndex(2)
    existing = owner.new_tab(name="Comparison")
    existing.workspace.add_row("long", "ABCDE")
    existing._refresh()
    owner.tabs.setCurrentIndex(0)
    host.show()
    app.processEvents()
    source._restore_selected_cells([(first.row_id, 3), (first.row_id, 5), (last.row_id, 4)])

    def copy_to(name):
        index = source.table_model.residue_index(0, 0)
        source._context_menu(source.table.visualRect(index).center())
        menu = app.activePopupWidget()
        submenu = next(a.menu() for a in menu.actions() if a.text() == "Copy sequences to")
        assert all(a.text() != "View 1" for a in submenu.actions())
        next(a for a in submenu.actions() if a.text() == name).trigger()
        menu.close()
        app.processEvents()

    copy_to("New tab")
    new = owner.active_view
    assert [r.aligned for r in new.workspace.rows] == ["A-C", "DEF"]
    assert new.reference_row().name == "last"
    assert new.workspace.rows[0].chain is chain
    new.clear_highlights()
    assert first.highlights == {0: "#123456"}
    owner.tabs.setCurrentIndex(0)
    copy_to("Comparison")
    assert owner.active_view is existing
    assert [r.aligned for r in existing.workspace.rows] == ["ABCDE", "A-C--", "DEF--"]
    assert existing.workspace.copy_rows_from([first]) == []
    assert first.aligned == "A-C"


def test_sequence_selection_across_wraps(qt_host):
    from PySide6 import QtCore
    from PySide6.QtTest import QTest
    from src.tool import AntibodyMSATool

    app, host, _, _ = qt_host
    owner = AntibodyMSATool(Mock(), "Antibody MSA")
    view = owner.active_view
    for symbol in "ACDE":
        view.workspace.add_row(symbol, symbol * 249)
    view._refresh()
    host.resize(1000, 900)
    host.show()
    app.processEvents()
    app.processEvents()
    table, model = view.table, view.table_model
    span = view.layout.span
    assert 5 < span < 124
    left = QtCore.Qt.MouseButton.LeftButton
    modifiers = QtCore.Qt.KeyboardModifier

    def click_label(row, block, modifier=modifiers.NoModifier):
        y, _ = view.layout.cell(row, span * block)
        point = table.visualRect(model.index(y, 0)).center()
        QTest.mouseClick(table.viewport(), left, modifier, point)

    click_label(1, 1)
    assert view.selected_sequence_text() == "C" * 249
    assert all(table.selectionModel().isSelected(model.residue_index(1, c)) for c in range(249))
    click_label(2, 0, modifiers.ShiftModifier)
    assert view.selected_sequence_text().splitlines() == ["C" * 249, "D" * 249]
    click_label(1, 0, modifiers.ControlModifier)
    assert view.selected_sequence_text() == "D" * 249
    view.wrap_checkbox.setChecked(False)
    assert table.selectionModel().isSelected(model.residue_index(2, 248))
    view.wrap_checkbox.setChecked(True)
    app.processEvents()
    span = view.layout.span
    start = table.visualRect(model.residue_index(1, span - 2)).center()
    end = table.visualRect(model.residue_index(1, span + 2)).center()
    QTest.mousePress(table.viewport(), left, pos=start)
    QTest.mouseMove(table.viewport(), end)
    QTest.mouseRelease(table.viewport(), left, pos=end)
    assert view.selected_sequence_text() == "CCCCC"
    QTest.mousePress(table.viewport(), left, pos=end)
    QTest.mouseMove(table.viewport(), start)
    QTest.mouseRelease(table.viewport(), left, pos=start)
    assert view.selected_sequence_text() == "CCCCC"


def test_wrapped_table(qt_host, tmp_path):
    from PySide6 import QtCore, QtGui, QtWidgets
    from src.tool import AntibodyMSATool

    app, host, host_file, window = qt_host
    owner = AntibodyMSATool(Mock(), "Antibody MSA")
    tool = owner.active_view
    ws = tool.workspace
    row, _ = ws.add_row("first", "A" * 250)
    other, _ = ws.add_row("second", "A" * 180 + "Y" + "A" * 69)
    row.annotations[ws.scheme] = [None] * 180 + [ResidueAnnotation(105, region="CDR3")] * 8
    tool._refresh()
    host.show()
    app.processEvents()
    app.processEvents()
    from PySide6.QtTest import QTest
    bar = window.findChild(QtWidgets.QMenuBar)
    assert bar.isVisible() and not bar.isNativeMenuBar()
    assert host.menuBar().actions() == [host_file.menuAction()]
    actions = bar.actions()
    assert [a.text() for a in actions] == ["File", "Edit", "Select", "View", "Align", "Color"]
    QTest.mouseClick(bar, QtCore.Qt.MouseButton.LeftButton, pos=bar.actionGeometry(actions[0]).center())
    assert actions[0].menu().isVisible()
    # The open popup holds the mouse grab, even when the pointer is over the bar.
    popup = actions[0].menu()
    target = bar.mapToGlobal(bar.actionGeometry(actions[1]).center())
    app.sendEvent(popup, QtGui.QMouseEvent(
        QtCore.QEvent.Type.MouseMove, QtCore.QPointF(popup.mapFromGlobal(target)),
        QtCore.QPointF(target), QtCore.Qt.MouseButton.NoButton,
        QtCore.Qt.MouseButton.NoButton, QtCore.Qt.KeyboardModifier.NoModifier,
    ))
    app.processEvents()
    assert actions[1].menu().isVisible() and not actions[0].menu().isVisible()
    actions[1].menu().close()
    assert 0 < tool.layout.span < 180
    assert [tool.table.columnWidth(i) for i in range(4)] == [120, 40, 80, 15]
    tool.table.setColumnWidth(0, 145)
    app.processEvents()
    tool.apply_combo.setCurrentIndex(2)
    consensus = tool.table_model.residue_index(-1, 180)
    background = QtCore.Qt.ItemDataRole.BackgroundRole
    assert consensus.data(background).color().name() == tool.palette.color("A").lower()
    assert tool.layout.cdr
    assert tool.table_model.index(1, 0).data() == "CDR"
    ruler = tool.table_model.index(tool.layout.stride, 4)
    tool.table.scrollTo(ruler)
    QTest.mouseClick(tool.table.viewport(), QtCore.Qt.MouseButton.LeftButton,
                     pos=tool.table.visualRect(ruler).center())
    assert set(tool.table.selectedIndexes()) == {
        tool.table_model.residue_index(i, tool.layout.span + 1) for i in range(2)
    }
    viewport = tool.table.viewport()
    def ruler_point(x):
        return tool.table.visualRect(tool.table_model.index(ruler.row(), x + 3)).center()

    QTest.mousePress(viewport, QtCore.Qt.MouseButton.LeftButton, pos=ruler_point(4))
    QTest.mouseMove(viewport, ruler_point(8))
    assert len(tool.table.selectedIndexes()) == 10
    QTest.mouseMove(viewport, ruler_point(2))
    QTest.mouseRelease(viewport, QtCore.Qt.MouseButton.LeftButton, pos=ruler_point(2))
    assert set(tool.table.selectedIndexes()) == {
        tool.table_model.residue_index(i, tool.layout.span + x)
        for i in range(2) for x in range(2, 5)
    }
    ctrl = QtCore.Qt.KeyboardModifier.ControlModifier
    QTest.mousePress(viewport, QtCore.Qt.MouseButton.LeftButton, ctrl, ruler_point(4))
    QTest.mouseMove(viewport, ruler_point(6))
    QTest.mouseRelease(viewport, QtCore.Qt.MouseButton.LeftButton, ctrl, ruler_point(6))
    assert set(tool.table.selectedIndexes()) == {
        tool.table_model.residue_index(i, tool.layout.span + x)
        for i in range(2) for x in (2, 3, 5, 6)
    }
    tool.table.clearSelection()
    id_column = tool.table_model.columnCount() - 1
    second_y = tool.table_model.residue_index(1, 180).row()
    assert tool.table_model.index(second_y, id_column).data() == "99.6"
    tool.reference_combo.setCurrentIndex(1)
    assert tool.table_model.index(second_y, id_column).data() == "100.0"
    tool.reference_combo.setCurrentIndex(0)
    tool.color_combo.setCurrentIndex(1)
    assert consensus.data(background).color().name() == CDR_COLORS["CDR3"]
    assert tool.table_model.residue_index(-1, 179).data(background) is None
    tool.color_combo.setCurrentIndex(0)
    tool.consensus_checkbox.setChecked(False)
    assert tool.residue_color(row, 180) is None
    assert tool.residue_color(other, 180)
    index = tool.table_model.residue_index(1, 180)
    assert index.data() == "Y"
    tool.table.selectionModel().select(index, QtCore.QItemSelectionModel.SelectionFlag.Select)
    tool.paint_selected("#123456")
    assert other.highlights == {180: "#123456"}
    snapshot = owner.take_snapshot(tool.session, None)["tabs"][0]
    restored = AlignmentWorkspace.restore(snapshot["workspace"])
    assert restored.rows[1].highlights == other.highlights
    tool.scale_spin.setValue(20)
    assert tool.table.columnWidth(0) == 145
    assert tool.table.columnWidth(3) == 20
    assert tool.selected_sequence_text() == "Y"
    tool.export_picture(tmp_path / "wrapped.png")
    tool.wrap_checkbox.setChecked(False)
    assert tool.selected_sequence_text() == "Y"
    assert tool.table_model.index(2, 183).data() == "Y"
    tool.paint_selected(None)
    assert not other.highlights
    tool.wrap_checkbox.setChecked(True)
    app.processEvents()
    app.processEvents()
    split = tool.layout.span
    other.aligned = "A" * (split - 1) + "-Y" + "A" * 5 + "Y"
    other.sequence = other.aligned.replace("-", "")
    tool._refresh()
    assert tool.layout.span == split
    tool.find_edit.setText("ay")
    tool.find_motif()
    assert tool.selected_sequence_text() == "AY"
    assert len({index.row() for index in tool.table.selectedIndexes()}) == 2
    tool.find_motif(-1)
    assert tool.find_count.text() == "2/2"
    tool.cdr_action.setChecked(False)
    assert not tool.layout.cdr
    assert tool.selected_sequence_text() == "AY"
    tool.reference_combo.setCurrentIndex(1)
    tool.sort_by_identity()
    assert ws.rows[0] is other
    assert tool.selected_sequence_text() == "AY"
    header = tool.table.horizontalHeader()
    header.customContextMenuRequested.emit(QtCore.QPoint(10, 5))
    menu = app.activePopupWidget()
    directions = [a for a in menu.actions() if not a.isSeparator() and not a.menu()]
    assert len(directions) == 2
    directions[0].trigger()
    assert ws.rows[0] is row
    assert tool.reference_row() is other
    directions[1].trigger()
    menu.close()
    assert ws.rows[0] is other
    assert tool.selected_sequence_text() == "AY"
    cell = tool.table_model.residue_index(0, 0)
    tool.table.setCurrentIndex(cell)
    assert not tool.table_model.setData(cell, "W")
    tool.edit_mode.setChecked(True)
    original = other.sequence
    QTest.keyClick(tool.table, QtCore.Qt.Key.Key_Space)
    assert other.aligned.startswith("-A")
    assert other.sequence == original and not other.detached
    QTest.keyClicks(tool.table, "w")
    assert other.sequence == "W" + original[1:]
    tool.undo_sequence()
    assert other.sequence == original and not other.detached
    tool.redo_sequence()
    assert other.sequence.startswith("W")
    tool.edit_style.setCurrentIndex(1)
    QTest.keyClicks(tool.table, "cf")
    assert other.sequence.startswith("WCF")
    QTest.keyClick(tool.table, QtCore.Qt.Key.Key_Backspace)
    assert other.sequence.startswith("WC" + original[1])
    QTest.keyClick(tool.table, QtCore.Qt.Key.Key_Escape)
    assert not tool.edit_mode.isChecked()


def test_paint_follows_residues_across_gaps_and_edits():
    ws = AlignmentWorkspace()
    row, _ = ws.add_row("row", "ABC")
    row.highlights = {1: "#123456", 2: "#abcdef"}
    ws.apply_alignment({"1": "A-BC"})
    row.replace_symbol(1, "X")
    assert row.highlights == {2: "#123456", 3: "#abcdef"}
    row.replace_symbol(2, "-")
    assert row.highlights == {2: "#abcdef"}
