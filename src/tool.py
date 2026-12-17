"""Dockable/floating Antibody MSA user interface."""

import threading
from collections import Counter, defaultdict
from copy import copy
from pathlib import Path

from chimerax.core.tools import ToolInstance

from .display import Layout, identity, motif_hits
from .palette import CDR_COLORS, AminoPalette, PaletteError
from .workspace import VALID_SCHEMES, AlignmentWorkspace, RowSource, parse_fasta

CONSENSUS_BAND = "#E6E7E9"
RULER_BAND = "#F2F2F3"
BAND_TEXT = "#505258"
ID_WIDTH = 56
SORT_FIELDS = ("Sequence name", "Chain type", "Source", "Identity", "Sequence length")


def _source_label(row):
    if row.detached:
        return "Detached"
    if row.numbering_error:
        return "Unnumbered"
    return row.source.value.title()


def _qt_value(container, legacy_name, scoped_name):
    value = getattr(container, legacy_name, None)
    if value is not None:
        return value
    scope_name, member_name = scoped_name.split(".")
    return getattr(getattr(container, scope_name), member_name)


class _AsyncCall:
    """Run a blocking operation and marshal its result back to Qt's GUI thread."""

    def __init__(self, operation, callback):
        from Qt.QtCore import QObject, Signal, Qt

        class Signals(QObject):
            finished = Signal(object, object)

        # A tab can be closed while its worker is still running.
        self.signals = Signals()
        self.signals.finished.connect(callback, Qt.ConnectionType.QueuedConnection)

        def run():
            try:
                result, error = operation(), None
            except Exception as caught:
                result, error = None, caught
            self.signals.finished.emit(result, error)

        self.thread = threading.Thread(target=run, daemon=True)
        self.thread.start()


class AntibodyAlignmentModel:
    """Factory for a QAbstractTableModel; kept indirect for Qt import timing."""

    @staticmethod
    def create(tool):
        from Qt.QtCore import QAbstractTableModel, QModelIndex, Qt
        from Qt.QtGui import QBrush, QColor

        display_role = _qt_value(Qt, "DisplayRole", "ItemDataRole.DisplayRole")
        edit_role = _qt_value(Qt, "EditRole", "ItemDataRole.EditRole")
        background_role = _qt_value(Qt, "BackgroundRole", "ItemDataRole.BackgroundRole")
        tooltip_role = _qt_value(Qt, "ToolTipRole", "ItemDataRole.ToolTipRole")
        text_alignment_role = _qt_value(
            Qt, "TextAlignmentRole", "ItemDataRole.TextAlignmentRole"
        )
        horizontal = _qt_value(Qt, "Horizontal", "Orientation.Horizontal")
        align_center = _qt_value(Qt, "AlignCenter", "AlignmentFlag.AlignCenter")
        item_is_enabled = _qt_value(Qt, "ItemIsEnabled", "ItemFlag.ItemIsEnabled")
        item_is_selectable = _qt_value(Qt, "ItemIsSelectable", "ItemFlag.ItemIsSelectable")
        item_is_drag_enabled = _qt_value(Qt, "ItemIsDragEnabled", "ItemFlag.ItemIsDragEnabled")
        item_is_drop_enabled = _qt_value(Qt, "ItemIsDropEnabled", "ItemFlag.ItemIsDropEnabled")
        item_is_editable = _qt_value(Qt, "ItemIsEditable", "ItemFlag.ItemIsEditable")
        move_action = _qt_value(Qt, "MoveAction", "DropAction.MoveAction")

        class Model(QAbstractTableModel):
            META_COLUMNS = 3

            def rowCount(self, parent=QModelIndex()):
                return (
                    0
                    if parent.isValid()
                    else tool.layout.height
                )

            def columnCount(self, parent=QModelIndex()):
                if parent.isValid():
                    return 0
                return self.META_COLUMNS + tool.layout.span + 1

            def is_id(self, column):
                return column == self.META_COLUMNS + tool.layout.span

            def sequence_column(self, index):
                return tool.layout.column(index.row(), index.column() - self.META_COLUMNS)

            def residue_index(self, row, column):
                y, x = tool.layout.cell(row, column)
                return self.index(y, x + self.META_COLUMNS)

            def data(self, index, role=display_role):
                if not index.isValid():
                    return None
                column = index.column()
                logical = tool.layout.row(index.row())
                sequence_column = self.sequence_column(index)
                if self.is_id(column):
                    if logical == -2 and role == background_role:
                        return QBrush(QColor(RULER_BAND))
                    if logical < 0:
                        return None
                    if role == text_alignment_role:
                        return align_center
                    if role == display_role:
                        return "%.1f" % tool.identities[logical]
                    if role == tooltip_role:
                        return "Identity to reference over all columns except shared gaps"
                    return None
                if logical == -3:
                    if column == 0 and role == display_role:
                        return "CDR"
                    return None
                if logical == -2:
                    if (role == tooltip_role and column >= self.META_COLUMNS
                            and sequence_column < tool.layout.width):
                        return "Select position %d across all sequences" % (sequence_column + 1)
                    if role == background_role:
                        return QBrush(QColor(RULER_BAND))
                    if role == _qt_value(Qt, "ForegroundRole", "ItemDataRole.ForegroundRole"):
                        return QBrush(QColor(BAND_TEXT))
                    if role == display_role and column == 0:
                        start = tool.layout.column(index.row(), 0)
                        return "%d–%d" % (start + 1, min(start + tool.layout.span, tool.layout.width))
                    return None
                if logical == -1:
                    if column < self.META_COLUMNS:
                        if role == background_role:
                            return QBrush(QColor(CONSENSUS_BAND))
                        if role == _qt_value(Qt, "ForegroundRole", "ItemDataRole.ForegroundRole"):
                            return QBrush(QColor(BAND_TEXT))
                        if role == _qt_value(Qt, "FontRole", "ItemDataRole.FontRole"):
                            font = tool.table.font()
                            font.setBold(True)
                            return font
                    if role == display_role:
                        if column == 0:
                            return "Consensus"
                        if column < self.META_COLUMNS:
                            return ""
                        sequence = tool.consensus
                        return (
                            sequence[sequence_column]
                            if sequence_column < len(sequence)
                            else ""
                        )
                    if role == background_role and column >= self.META_COLUMNS:
                        color = tool.consensus_color(sequence_column)
                        return QBrush(QColor(color)) if color else None
                    if role == text_alignment_role:
                        return align_center
                    return None
                row = tool.workspace.rows[logical]
                if column == 0 and row is tool.reference_row():
                    if role == _qt_value(Qt, "FontRole", "ItemDataRole.FontRole"):
                        font = tool.table.font()
                        font.setBold(True)
                        return font
                    if role == _qt_value(Qt, "ForegroundRole", "ItemDataRole.ForegroundRole"):
                        dark = tool.table.palette().base().color().lightness() < 125
                        return QBrush(QColor("#e4c47d" if dark else "#886014"))
                if role in (display_role, edit_role):
                    if column == 0:
                        return row.name
                    if column == 1:
                        return row.chain_type or "—"
                    if column == 2:
                        return _source_label(row)
                    return (
                        row.aligned[sequence_column]
                        if sequence_column < len(row.aligned)
                        else ""
                    )
                if column >= self.META_COLUMNS:
                    symbol = (
                        row.aligned[sequence_column]
                        if sequence_column < len(row.aligned)
                        else ""
                    )
                    if role == background_role and symbol:
                        color = tool.residue_color(row, sequence_column)
                        return QBrush(QColor(color)) if color else None
                    if role == text_alignment_role:
                        return align_center
                    if role == tooltip_role and symbol:
                        annotation = row.annotation_at_column(tool.workspace.scheme, sequence_column)
                        details = [
                            "%s; alignment column %d" % (row.name, sequence_column + 1)
                        ]
                        if annotation:
                            details.append(
                                "%s %s"
                                % (tool.workspace.scheme.upper(), annotation.label)
                            )
                            if annotation.region:
                                details.append(annotation.region)
                        residue = row.residue_at_column(sequence_column)
                        if residue is not None:
                            details.append(str(residue))
                        return "; ".join(details)
                return None

            def setData(self, index, value, role=edit_role):
                if role != edit_role or not index.isValid() or not tool.edit_mode.isChecked():
                    return False
                row_index = tool._workspace_row_index(index.row())
                sequence_column = self.sequence_column(index)
                if row_index is None or index.column() < self.META_COLUMNS or self.is_id(index.column()):
                    return False
                row = tool.workspace.rows[row_index]
                if sequence_column >= len(row.aligned):
                    return False
                text = str(value)
                symbol = "-" if not text or text.isspace() else text.strip().upper()
                if len(symbol) != 1 or (symbol != "-" and symbol != "*" and not symbol.isalpha()):
                    tool._status("Enter one amino-acid letter, * or Space for a gap.")
                    return False
                return tool.edit_sequence(row_index, sequence_column, symbol)

            def headerData(self, section, orientation, role=display_role):
                if role != display_role:
                    return None
                if orientation == horizontal:
                    if self.is_id(section):
                        return "ID %"
                    if section < self.META_COLUMNS:
                        return ("Sequence", "Type", "Source")[section]
                    column = section - self.META_COLUMNS
                    if not tool.layout.wrap and column % 10 == 0:
                        return str(column + 1)
                    return ""
                return str(section + 1)

            def flags(self, index):
                if not index.isValid():
                    return item_is_drop_enabled
                flags = item_is_enabled | item_is_selectable
                if self.is_id(index.column()) or tool.layout.row(index.row()) <= -2 or (
                    index.column() >= self.META_COLUMNS
                    and self.sequence_column(index) >= tool.layout.width
                ):
                    return item_is_enabled
                if tool._workspace_row_index(index.row()) is not None:
                    # Residue cells must remain available for click-and-drag
                    # range selection.  Rows are draggable only by their
                    # Sequence/Type/Source cells.
                    if index.column() < self.META_COLUMNS:
                        flags |= item_is_drag_enabled
                    elif tool.edit_mode.isChecked():
                        flags |= item_is_editable
                    flags |= item_is_drop_enabled
                return flags

            def supportedDropActions(self):
                return move_action

            def mimeTypes(self):
                return ["application/x-chimerax-antibody-msa-rows"]

            def mimeData(self, indexes):
                from Qt.QtCore import QByteArray, QMimeData

                row_ids = []
                for index in indexes:
                    row_index = tool._workspace_row_index(index.row())
                    if row_index is not None:
                        row_id = tool.workspace.rows[row_index].row_id
                        if row_id not in row_ids:
                            row_ids.append(row_id)
                data = QMimeData()
                data.setData(
                    self.mimeTypes()[0],
                    QByteArray(",".join(str(row_id) for row_id in row_ids).encode("ascii")),
                )
                return data

            def dropMimeData(self, data, action, row, column, parent):
                mime_type = self.mimeTypes()[0]
                if action != move_action or not data.hasFormat(mime_type):
                    return False
                try:
                    row_ids = [
                        int(value)
                        for value in bytes(data.data(mime_type)).decode("ascii").split(",")
                        if value
                    ]
                except (TypeError, ValueError, UnicodeError):
                    return False
                view_row = row if row >= 0 else parent.row()
                if view_row < 0:
                    destination = len(tool.workspace.rows)
                else:
                    destination = (len(tool.workspace.rows) if view_row >= self.rowCount()
                                   else max(0, tool.layout.row(view_row)))
                return tool.move_rows_to(row_ids, destination)

            def reset(self, layout):
                self.beginResetModel()
                tool.layout = layout
                self.endResetModel()

        # QAbstractTableModel expects a QObject parent.  AntibodyMSATool is a
        # ChimeraX ToolInstance, not a QObject; parent the model to its view so
        # Qt owns and disposes it with the widget.
        return Model(tool.table)


class AntibodyCellDelegate:
    """Factory for residue cells that show both character and scheme position."""

    @staticmethod
    def create(tool):
        from Qt.QtCore import Qt
        from Qt.QtGui import QColor, QPen
        from Qt.QtWidgets import QStyledItemDelegate, QStyle

        align_center = _qt_value(Qt, "AlignCenter", "AlignmentFlag.AlignCenter")

        class Delegate(QStyledItemDelegate):
            def paint(self, painter, option, index):
                if index.column() < tool.table_model.META_COLUMNS or tool.table_model.is_id(index.column()):
                    return super().paint(painter, option, index)
                logical = tool.layout.row(index.row())
                sequence_column = tool.table_model.sequence_column(index)
                if logical == -3:
                    if sequence_column >= len(tool.cdr_regions):
                        return
                    region = tool.cdr_regions[sequence_column]
                    if region:
                        painter.save()
                        painter.setClipRect(option.rect)
                        painter.fillRect(option.rect, QColor(CDR_COLORS[region]))
                        painter.setPen(QColor("#302933"))
                        if option.rect.width() >= painter.fontMetrics().horizontalAdvance(region):
                            painter.drawText(option.rect, align_center, region)
                        painter.restore()
                    return
                if logical == -2:
                    painter.save()
                    painter.fillRect(option.rect, QColor(RULER_BAND))
                    painter.setPen(QColor(BAND_TEXT))
                    painter.setClipRect(option.rect)
                    # Draw each visible slice of a multi-digit label in its own cell.
                    start = sequence_column - (sequence_column % tool.layout.span)
                    tick = ((sequence_column + 6) // 10) * 10
                    if start < tick <= min(start + tool.layout.span, tool.layout.width):
                        shift = (tick - sequence_column - 1) * tool.column_width
                        rect = option.rect.translated(shift, 0)
                        center = rect.center().x()
                        painter.drawLine(center, rect.bottom() - 3, center, rect.bottom())
                        label = str(tick)
                        half = painter.fontMetrics().horizontalAdvance(label) // 2 + 1
                        left = rect.left() - (tick - start - 1) * tool.column_width
                        right = left + tool.layout.span * tool.column_width
                        offset = max(left + half, min(center, right - half)) - center
                        label_rect = rect.translated(offset, -2).adjusted(-half, 0, half, 0)
                        painter.drawText(label_rect, align_center, label)
                    painter.restore()
                    return
                row = tool.workspace.rows[logical] if logical >= 0 else None
                annotation = row.annotation_at_column(
                    tool.workspace.scheme, sequence_column
                ) if row else None
                main_option = type(option)(option)
                if tool.show_numbering and row:
                    main_option.rect.setBottom(
                        option.rect.top() + int(option.rect.height() * 0.62)
                    )
                painter.save()
                painter.setClipRect(option.rect)
                brush = index.data(_qt_value(Qt, "BackgroundRole", "ItemDataRole.BackgroundRole"))
                if brush:
                    painter.fillRect(option.rect, brush)
                ink = (QColor("white" if brush.color().lightness() < 125 else "#111111")
                       if brush else option.palette.text().color())
                painter.setPen(ink)
                painter.drawText(main_option.rect, align_center, index.data() or "")
                if logical == -1:
                    painter.setPen(QPen(QColor(CONSENSUS_BAND), 1))
                    painter.drawLine(option.rect.bottomLeft(), option.rect.bottomRight())
                if annotation:
                    if tool.show_numbering:
                        small = painter.font()
                        small.setPixelSize(
                            max(2, round(tool._scaled_font_pixels() * 0.65))
                        )
                        painter.setFont(small)
                        painter.setPen(ink)
                        label_rect = option.rect.adjusted(
                            0, int(option.rect.height() * 0.55), 0, -1
                        )
                        painter.drawText(label_rect, align_center, annotation.label)
                    if (
                        tool.workspace.color_mode == "residue"
                        and tool.apply_to != "none"
                        and annotation.region in CDR_COLORS
                    ):
                        painter.setPen(
                            QPen(
                                QColor(CDR_COLORS[annotation.region]),
                                max(1, round(tool.column_width / 12)),
                            )
                        )
                        painter.drawLine(
                            option.rect.bottomLeft(), option.rect.bottomRight()
                        )
                if option.state & QStyle.StateFlag.State_Selected:
                    background = brush.color() if brush else option.palette.base().color()
                    border = QColor("#444444" if background.lightness() >= 125 else "#dddddd")
                    border.setAlpha(165)
                    painter.setPen(QPen(border, 1))
                    painter.drawRect(option.rect.adjusted(1, 1, -1, -1))
                painter.restore()

        return Delegate(tool.table)


class AntibodyMSATool(ToolInstance):
    SESSION_SAVE = True
    SESSION_ENDURING = False
    help = "help:user/tools/antibody_msa.html"
    _instance_by_session = {}

    @classmethod
    def get_or_create(cls, session, tool_name="Antibody MSA"):
        # A failed start or an in-place bundle reinstall can leave a registered
        # ToolInstance whose window was created before its widgets.  Do not
        # resurrect that blank shell.
        candidates = [
            tool
            for tool in session.tools.list()
            if getattr(tool, "display_name", None) == "Antibody MSA"
        ]
        instance = next(
            (
                tool
                for tool in candidates
                if isinstance(tool, cls) and getattr(tool, "_ui_ready", False)
            ),
            None,
        )
        for stale in candidates:
            if stale is not instance:
                try:
                    stale.delete()
                except Exception:
                    session.logger.warning("Could not remove a stale Antibody MSA window")
        if instance is None:
            instance = cls(session, tool_name)
        cls._instance_by_session[session] = instance
        instance.tool_window.shown = True
        return instance

    def __init__(self, session, tool_name, *, workspace=None, palette=None, snapshot=None):
        super().__init__(session, tool_name)
        self.display_name = "Antibody MSA"
        self._ui_ready = False
        self._selection_handler = None
        self._pending_selection = None
        self._model_handler = None
        self._numbering_engine = None
        self._numbering_lock = threading.Lock()
        self._views = {}
        self._next_view = 1
        from chimerax.ui import MainToolWindow
        from Qt.QtWidgets import QTabWidget, QToolButton, QVBoxLayout

        self.tool_window = MainToolWindow(self, close_destroys=False)
        try:
            outer = QVBoxLayout()
            self.tool_window.ui_area.setLayout(outer)
            outer.setContentsMargins(0, 0, 0, 0)
            self.tabs = QTabWidget()
            self.tabs.setDocumentMode(True)
            self.tabs.setMovable(True)
            self.tabs.setTabsClosable(True)
            self.tabs.tabCloseRequested.connect(self.close_tab)
            self.tabs.tabBarDoubleClicked.connect(self.rename_tab)
            self.tabs.currentChanged.connect(self._tab_changed)
            plus = QToolButton()
            plus.setText("+")
            plus.setToolTip("New alignment tab")
            plus.setAutoRaise(True)
            plus.clicked.connect(lambda: self.new_tab())
            self.tabs.setCornerWidget(plus)
            outer.addWidget(self.tabs)
            if snapshot:
                # Older sessions stored a single alignment directly on the tool.
                for data in snapshot.get("tabs") or [snapshot]:
                    self.new_tab(data=data, name=data.get("title"))
                self.tabs.setCurrentIndex(snapshot.get("active_tab", 0))
            else:
                self.new_tab(workspace=workspace, palette=palette)
            self._install_handlers()
            self.tool_window.manage("side")
            self._ui_ready = True
        except Exception:
            self.delete()
            raise

    @property
    def active_view(self):
        return self._views.get(self.tabs.currentWidget())

    def new_tab(self, *, name=None, data=None, workspace=None, palette=None):
        from Qt.QtWidgets import QWidget

        if not name:
            titles = {self.tabs.tabText(i) for i in range(self.tabs.count())}
            while "View %d" % self._next_view in titles:
                self._next_view += 1
            name = "View %d" % self._next_view
            self._next_view += 1
        page = QWidget()
        if data is None:
            view = AlignmentView(self, page, workspace=workspace, palette=palette)
        else:
            view = AlignmentView.restore(self, page, data)
        self._views[page] = view
        self.tabs.addTab(page, name)
        self.tabs.setCurrentWidget(page)
        return view

    def duplicate_tab(self):
        name = self.tabs.tabText(self.tabs.currentIndex())
        return self.new_tab(name=name + " copy", data=self.active_view.snapshot())

    def rename_tab(self, index):
        from Qt.QtWidgets import QInputDialog

        if index < 0:
            return
        title, ok = QInputDialog.getText(self.tabs, "Rename tab", "Name:", text=self.tabs.tabText(index))
        if ok and title.strip():
            self.tabs.setTabText(index, title.strip())

    def close_tab(self, index):
        from Qt.QtWidgets import QMessageBox

        page = self.tabs.widget(index)
        if page is None:
            return
        view = self._views[page]
        if view.workspace.rows:
            answer = QMessageBox.question(
                self.tabs, "Close alignment", 'Close "%s" and discard its alignment?' % self.tabs.tabText(index)
            )
            if answer != QMessageBox.StandardButton.Yes:
                return
        view.closed = True
        self.tabs.removeTab(index)
        del self._views[page]
        page.deleteLater()
        if not self.tabs.count():
            self.new_tab()

    def _tab_changed(self, index):
        if index >= 0:
            self.active_view.reflow_timer.start(0)

    def _install_handlers(self):
        from chimerax.core.selection import SELECTION_CHANGED
        from chimerax.core.models import REMOVE_MODELS

        self._selection_handler = self.session.triggers.add_handler(
            SELECTION_CHANGED, self._structure_selection_changed
        )
        self._model_handler = self.session.triggers.add_handler(REMOVE_MODELS, self._models_removed)

    def _structure_selection_changed(self, *args):
        # ChimeraX can deliver the echo of a table selection after switching tabs.
        if self._pending_selection is not None:
            from chimerax.atomic import selected_residues

            expected, self._pending_selection = self._pending_selection, None
            if expected == frozenset(selected_residues(self.session)):
                return
        if self.active_view:
            self.active_view._structure_selection_changed(*args)

    def _models_removed(self, trigger, models):
        self._pending_selection = None
        for view in self._views.values():
            view._models_removed(trigger, models)

    def take_snapshot(self, session, flags):
        return {
            "version": 2,
            "active_tab": self.tabs.currentIndex(),
            "tabs": [
                dict(self._views[self.tabs.widget(i)].snapshot(), title=self.tabs.tabText(i))
                for i in range(self.tabs.count())
            ],
        }

    @classmethod
    def restore_snapshot(cls, session, data):
        tool = cls(session, "Antibody MSA", snapshot=data)
        cls._instance_by_session[session] = tool
        return tool

    def delete(self):
        for view in self._views.values():
            view.closed = True
        for handler in (self._selection_handler, self._model_handler):
            if handler is not None:
                handler.remove()
        self._instance_by_session.pop(self.session, None)
        super().delete()


class AlignmentView:
    """One alignment tab, with its own UI, workspace and pending jobs."""

    def __init__(self, owner, page, *, workspace=None, palette=None):
        self.owner = owner
        self.session = owner.session
        self.page = page
        self.tool_window = owner.tool_window
        self.closed = False
        self.workspace = workspace or AlignmentWorkspace()
        self.palette = palette or self._default_palette()
        self.show_consensus = True
        self.show_numbering = True
        self.column_width = 15
        self.meta_widths = [120, 40, 80]
        self.layout = Layout(0, 0, 1, True, True)
        self.consensus = ""
        self.identities = []
        self.cdr_regions = []
        self._find_index = -1
        self._undo_edits = []
        self._redo_edits = []
        self._edit_generation = None
        self.apply_to = "all"
        self._alignment_request = 0
        self._alignment_mode = "numbering"
        self.picture_scale = 2
        self._alignment_lock = threading.Lock()
        self._async_jobs = set()
        self._updating_selection = False
        self._build_ui()

    def _default_palette(self):
        path = Path(__file__).parent / "data" / "default.csmsa"
        return AminoPalette.from_file(path)

    def _build_ui(self):
        from Qt.QtCore import Qt, QTimer
        from Qt.QtGui import QKeySequence, QShortcut
        from Qt.QtWidgets import (
            QAbstractItemView,
            QCheckBox,
            QComboBox,
            QHBoxLayout,
            QHeaderView,
            QLineEdit,
            QMenuBar,
            QLabel,
            QPushButton,
            QSizePolicy,
            QSpinBox,
            QTableView,
            QToolButton,
            QVBoxLayout,
            QWidget,
        )

        outer = QVBoxLayout()
        outer.setContentsMargins(4, 0, 4, 4)
        outer.setSpacing(0)
        self.page.setLayout(outer)
        self.page.setMinimumSize(640, 260)

        class ControlRow(QHBoxLayout):
            """Share the transparent margins around native macOS controls."""

            shared_height = None

            def sizeHint(self):
                size = super().sizeHint()
                if self.shared_height is not None:
                    size.setHeight(self.shared_height)
                    return size
                height = max((self.itemAt(i).sizeHint().height() for i in range(self.count())),
                             default=0)
                size.setHeight(min(size.height(), height + 2))
                return size

            def minimumSize(self):
                size = super().minimumSize()
                size.setHeight(min(size.height(), self.sizeHint().height()))
                return size

            def setGeometry(self, rect):
                extra = max(0, super().sizeHint().height() - rect.height())
                bounds = rect.adjusted(0, -(extra // 2), 0, extra - extra // 2)
                super().setGeometry(bounds)
                if self.shared_height is not None:
                    # The leading labels provide a common baseline despite asymmetric native margins.
                    offset = rect.center().y() - self.itemAt(0).geometry().center().y()
                    if offset:
                        super().setGeometry(bounds.translated(0, offset))

        display_controls = ControlRow()
        reference_controls = ControlRow()
        display_controls.setSpacing(6)
        reference_controls.setSpacing(6)
        group_gap = 8
        self._control_count = 0

        def button(label, callback, tip=None):
            widget = QPushButton(label)
            if callback is not None:
                widget.clicked.connect(callback)
            if tip:
                widget.setToolTip(tip)
            active_controls.addWidget(widget)
            self._control_count += 1
            return widget

        self.empty_banner = QLabel(
            "Antibody MSA — add selected/open structure chains or import FASTA"
        )
        self.empty_banner.setStyleSheet("font-weight: bold; padding: 4px;")

        # macOS registers a native menu with its top-level window during construction.
        # Disable that integration on an isolated parent before attaching to ChimeraX.
        staging_parent = QWidget()
        bar = QMenuBar(staging_parent)
        bar.setNativeMenuBar(False)
        outer.addWidget(bar)
        file_menu, edit, select, view, align, colors = [
            bar.addMenu(name) for name in ("File", "Edit", "Select", "View", "Align", "Color")
        ]
        menu_height = max(bar.actionGeometry(item).bottom() + 1 for item in bar.actions())
        if menu_height:
            bar.setMaximumHeight(menu_height + 2)

        def action(menu, label, callback):
            item = menu.addAction(label)
            item.triggered.connect(lambda checked=False: callback())
            self._control_count += 1
            return item

        action(file_menu, "New tab", self.owner.new_tab)
        action(file_menu, "Duplicate tab", self.owner.duplicate_tab)
        action(file_menu, "Rename tab…", lambda: self.owner.rename_tab(self.owner.tabs.currentIndex()))
        action(file_menu, "Close tab", lambda: self.owner.close_tab(self.owner.tabs.currentIndex()))
        file_menu.addSeparator()
        action(file_menu, "Add Selected", self.add_selected_chains)
        action(file_menu, "Add Open Chains…", self.show_chain_picker)
        action(file_menu, "Import FASTA…", self.import_fasta_dialog)
        file_menu.addSeparator()
        action(file_menu, "Export Alignment…", self.export_alignment_dialog)
        action(file_menu, "Export Picture…", self.export_picture_dialog)
        self.edit_mode = edit.addAction("Edit sequences")
        self.edit_mode.setCheckable(True)
        self.edit_mode.toggled.connect(self._toggle_edit)
        self.undo_edit = action(edit, "Undo sequence edit", self.undo_sequence)
        self.redo_edit = action(edit, "Redo sequence edit", self.redo_sequence)
        self.undo_edit.setEnabled(False)
        self.redo_edit.setEnabled(False)
        edit.addSeparator()
        action(edit, "Copy", self.copy_selected_sequences)
        action(edit, "Duplicate", self.duplicate_selected_rows)
        action(edit, "Remove", self.remove_selected_rows)
        edit.addSeparator()
        action(edit, "Move up", lambda: self.move_selected_rows(-1))
        action(edit, "Move down", lambda: self.move_selected_rows(1))
        self.sort_action = action(edit, "Sort by identity", self.sort_by_identity)
        action(select, "Find…", self.focus_find)
        action(select, "Next match", self.find_motif)
        action(select, "Previous match", lambda: self.find_motif(-1))
        action(select, "Clear selection", lambda: self.table.clearSelection())
        self.cdr_action = view.addAction("Show CDR band")
        self.cdr_action.setCheckable(True)
        self.cdr_action.setChecked(True)
        self.cdr_action.toggled.connect(lambda _: self._reflow())
        self.hide_numbers_button = view.addAction("Hide antibody numbers")
        self.hide_numbers_button.setCheckable(True)
        self.hide_numbers_button.toggled.connect(self.set_numbers_hidden)
        action(view, "Float / Dock", self.toggle_floating)
        action(colors, "Load Palette…", self.load_palette_dialog)
        action(colors, "Apply to Structures", self.apply_colors_to_structures)
        action(colors, "Clear all highlights", self.clear_highlights)
        for label, method in (
            ("Antibody numbering", "numbering"), ("Sequence", "sequence"),
            ("Structure (fit to reference)", "fit"),
            ("From current superposition", "current"),
        ):
            action(align, label, lambda method=method: self.realign(method))
        search_controls = ControlRow()
        search_controls.setContentsMargins(0, 0, 0, 0)
        search_controls.setSpacing(4)
        self.find_edit = QLineEdit()
        self.find_edit.setMaximumWidth(360)
        self.find_edit.setPlaceholderText("Find motif…")
        self.find_edit.setClearButtonEnabled(True)
        self.find_edit.textChanged.connect(self._reset_find)
        self.find_edit.returnPressed.connect(self.find_motif)
        self.find_shortcut = QShortcut(QKeySequence.Find, self.page)
        self.find_shortcut.setContext(Qt.ShortcutContext.WidgetWithChildrenShortcut)
        self.find_shortcut.activated.connect(self.focus_find)
        search_controls.addWidget(self.find_edit, 1)
        self.find_count = QLabel()
        self.find_count.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Preferred)
        search_controls.addWidget(self.find_count)
        active_controls = search_controls
        button("‹", lambda: self.find_motif(-1), "Previous match").setFixedWidth(30)
        button("›", lambda: self.find_motif(), "Next match").setFixedWidth(30)

        display_controls.addWidget(QLabel("Scheme:"))
        self.scheme_combo = QComboBox()
        self.scheme_combo.addItems([scheme.upper() for scheme in VALID_SCHEMES])
        self.scheme_combo.setCurrentText(self.workspace.scheme.upper())
        self.scheme_combo.currentTextChanged.connect(
            lambda text: self.set_scheme(text.lower())
        )
        display_controls.addWidget(self.scheme_combo)
        display_controls.addSpacing(group_gap)
        display_controls.addWidget(QLabel("Colors:"))
        self.color_combo = QComboBox()
        self.color_combo.addItems(["Residue Type", "CDR"])
        self.color_combo.setCurrentIndex(1 if self.workspace.color_mode == "cdr" else 0)
        self.color_combo.currentIndexChanged.connect(
            lambda index: self.set_color_mode("cdr" if index else "residue")
        )
        display_controls.addWidget(self.color_combo)
        display_controls.addSpacing(group_gap)
        display_controls.addWidget(QLabel("Apply to:"))
        self.apply_combo = QComboBox()
        for label, mode in (
            ("All residues", "all"), ("Differing from reference", "reference"),
            ("Differing from consensus", "consensus"), ("None", "none"),
        ):
            self.apply_combo.addItem(label, mode)
        self.apply_combo.currentIndexChanged.connect(self._apply_changed)
        display_controls.addWidget(self.apply_combo)
        display_controls.addStretch(1)
        display_controls.addLayout(search_controls, 1)

        reference_controls.addWidget(QLabel("Reference:"))
        self.reference_combo = QComboBox()
        self.reference_combo.setMaximumWidth(195)
        self.reference_combo.currentIndexChanged.connect(self._reference_changed)
        reference_controls.addWidget(self.reference_combo)
        reference_controls.addSpacing(group_gap)
        self.consensus_checkbox = QCheckBox("Consensus")
        self.consensus_checkbox.setChecked(self.show_consensus)
        self.consensus_checkbox.toggled.connect(self.set_consensus_visible)
        reference_controls.addWidget(self.consensus_checkbox)
        reference_controls.addSpacing(group_gap)
        self.wrap_checkbox = QCheckBox("Wrap alignment")
        self.wrap_checkbox.setChecked(True)
        self.wrap_checkbox.toggled.connect(lambda _: self._reflow())
        reference_controls.addWidget(self.wrap_checkbox)
        reference_controls.addSpacing(group_gap)
        reference_controls.addWidget(QLabel("Cell width:"))
        self.scale_spin = QSpinBox()
        self.scale_spin.setRange(6, 80)
        self.scale_spin.setSuffix(" px")
        self.scale_spin.setValue(self.column_width)
        self.scale_spin.valueChanged.connect(self.set_column_width)
        reference_controls.addWidget(self.scale_spin)
        reference_controls.addSpacing(group_gap)
        reference_controls.addWidget(QLabel("Picture scale:"))
        self.picture_scale_spin = QSpinBox()
        self.picture_scale_spin.setRange(1, 4)
        self.picture_scale_spin.setSuffix("×")
        self.picture_scale_spin.setValue(self.picture_scale)
        self.picture_scale_spin.valueChanged.connect(self.set_picture_scale)
        reference_controls.addWidget(self.picture_scale_spin)
        reference_controls.addStretch(1)

        active_controls = ControlRow()
        active_controls.setSpacing(4)
        active_controls.addWidget(QLabel("Paint selected:"))
        for color in ("#ff5858", "#ff9f43", "#ffeb55", "#86eb68", "#4ddac8",
                      "#50baff", "#9773ff", "#ff78c5"):
            swatch = button("", lambda checked=False, c=color: self.paint_selected(c), color)
            swatch.setFixedSize(21, 21)
            swatch.setStyleSheet("background: %s; border: 1px solid #888;" % color)
        button("Custom…", self.choose_highlight)
        button("Clear selected", lambda: self.paint_selected(None))
        active_controls.addStretch(1)
        self.edit_style = QComboBox()
        self.edit_style.addItems(["Overwrite", "Insert"])
        self.edit_style.hide()
        active_controls.addWidget(self.edit_style)
        edit_button = QToolButton()
        edit_button.setDefaultAction(self.edit_mode)
        active_controls.addWidget(edit_button)
        # Respect native control heights; only remove layout padding.
        rows = (display_controls, reference_controls, active_controls)
        for row in rows:
            row.setContentsMargins(0, 0, 0, 0)
            outer.addLayout(row)
        height = max(row.sizeHint().height() for row in rows)
        for row in rows:
            row.shared_height = height
            row.invalidate()
        outer.addWidget(self.empty_banner)

        self.reflow_timer = QTimer(self.page)
        self.reflow_timer.setSingleShot(True)
        self.reflow_timer.timeout.connect(self._reflow)
        tool = self

        class Table(QTableView):
            ruler_drag = None
            row_press = None
            row_anchor = None

            def mousePressEvent(self, event):
                self.ruler_drag = None
                self.row_press = None
                self.collapse_on_release = False
                index = self.indexAt(event.position().toPoint())
                if (event.button() == Qt.MouseButton.LeftButton and index.isValid()
                        and index.column() < tool.table_model.META_COLUMNS
                        and tool._workspace_row_index(index.row()) is not None):
                    self.row_press = event.position().toPoint()
                    self.collapse_on_release = (
                        event.modifiers() == Qt.KeyboardModifier.NoModifier
                        and self.selectionModel().isSelected(index)
                    )
                    if not self.collapse_on_release:
                        tool._select_sequence_rows(index, event.modifiers())
                    event.accept()
                    return
                if (event.button() == Qt.MouseButton.LeftButton and index.isValid()
                        and tool.layout.row(index.row()) == -2
                        and index.column() >= tool.table_model.META_COLUMNS
                        and not tool.table_model.is_id(index.column())):
                    tool._start_ruler_selection(index, event.modifiers())
                    event.accept()
                    return
                super().mousePressEvent(event)

            def mouseMoveEvent(self, event):
                if self.row_press is not None and event.buttons() & Qt.MouseButton.LeftButton:
                    from Qt.QtWidgets import QApplication

                    distance = (event.position().toPoint() - self.row_press).manhattanLength()
                    if distance >= QApplication.startDragDistance():
                        self.row_press = None
                        self.startDrag(Qt.DropAction.MoveAction)
                    event.accept()
                    return
                if self.ruler_drag is not None and event.buttons() & Qt.MouseButton.LeftButton:
                    self.drag_ruler(event.position().toPoint())
                    event.accept()
                    return
                super().mouseMoveEvent(event)

            def mouseReleaseEvent(self, event):
                if self.row_press is not None and event.button() == Qt.MouseButton.LeftButton:
                    if self.collapse_on_release:
                        index = self.indexAt(self.row_press)
                        if tool._workspace_row_index(index.row()) is not None:
                            tool._select_sequence_rows(index, Qt.KeyboardModifier.NoModifier)
                    self.row_press = None
                    event.accept()
                    return
                if self.ruler_drag is not None and event.button() == Qt.MouseButton.LeftButton:
                    self.drag_ruler(event.position().toPoint())
                    self.ruler_drag = None
                    event.accept()
                    return
                super().mouseReleaseEvent(event)

            def setSelection(self, rect, flags):
                # Across wraps, a viewport rectangle covers unrelated sequences.
                # Map both corners to the original alignment before selecting.
                if tool.layout.wrap and tool.layout.span:
                    a = self.indexAt(rect.topLeft())
                    b = self.indexAt(rect.bottomRight())
                    model = tool.table_model
                    if (a.isValid() and b.isValid()
                            and a.row() // tool.layout.stride != b.row() // tool.layout.stride
                            and all(model.META_COLUMNS <= idx.column() < model.columnCount() - 1
                                    and tool._workspace_row_index(idx.row()) is not None
                                    for idx in (a, b))):
                        rows = sorted(tool.layout.row(idx.row()) for idx in (a, b))
                        columns = [min(model.sequence_column(idx), tool.layout.width - 1)
                                   for idx in (a, b)]
                        cells = tool._alignment_selection(*rows, *columns)
                        self.selectionModel().select(cells, flags)
                        return
                super().setSelection(rect, flags)

            def drag_ruler(self, point):
                start, previous, base = self.ruler_drag
                y = self.rowAt(max(0, min(point.y(), self.viewport().height() - 1)))
                if y < 0:
                    y = tool.layout.height - 1
                section = self.columnAt(max(0, point.x()))
                x = section - tool.table_model.META_COLUMNS if section >= 0 else tool.layout.span - 1
                x = max(0, min(x, tool.layout.span - 1))
                end = min(tool.layout.column(y, x), tool.layout.width - 1)
                if end != previous:
                    tool._select_ruler_range(start, end, base)

            def keyPressEvent(self, event):
                if tool.edit_mode.isChecked() and tool._edit_key(event):
                    event.accept()
                    return
                super().keyPressEvent(event)

            def resizeEvent(self, event):
                super().resizeEvent(event)
                tool.reflow_timer.start(0)

        self.table = Table()
        self.table_model = AntibodyAlignmentModel.create(self)
        self.table.setModel(self.table_model)
        self.table.setItemDelegate(AntibodyCellDelegate.create(self))
        selection_behavior = _qt_value(
            QAbstractItemView, "SelectItems", "SelectionBehavior.SelectItems"
        )
        extended_selection = _qt_value(
            QAbstractItemView, "ExtendedSelection", "SelectionMode.ExtendedSelection"
        )
        self.table.setSelectionBehavior(selection_behavior)
        self.table.setSelectionMode(extended_selection)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.table.customContextMenuRequested.connect(self._context_menu)
        self.table.setDragEnabled(True)
        self.table.setAcceptDrops(True)
        self.table.setDropIndicatorShown(True)
        self.table.setDragDropMode(
            _qt_value(QAbstractItemView, "InternalMove", "DragDropMode.InternalMove")
        )
        self.table.setDefaultDropAction(
            _qt_value(Qt, "MoveAction", "DropAction.MoveAction")
        )
        self.table.setAlternatingRowColors(False)
        self.table.verticalHeader().setMinimumSectionSize(4)
        self.table.verticalHeader().hide()
        self.table.setShowGrid(False)
        header = self.table.horizontalHeader()
        header.setMinimumSectionSize(4)
        header.setSectionResizeMode(QHeaderView.ResizeMode.Fixed)
        for i, width in enumerate(self.meta_widths):
            header.setSectionResizeMode(i, QHeaderView.ResizeMode.Interactive)
            header.resizeSection(i, width)
        header.sectionResized.connect(self._meta_resized)
        header.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        header.customContextMenuRequested.connect(self._header_context_menu)
        header.sectionClicked.connect(
            lambda section: self.sort_by_identity() if self.table_model.is_id(section) else None
        )
        self.table.selectionModel().selectionChanged.connect(
            self._table_selection_changed
        )
        self.copy_shortcut = QShortcut(QKeySequence.Copy, self.table)
        self.copy_shortcut.setContext(Qt.ShortcutContext.WidgetShortcut)
        self.copy_shortcut.activated.connect(self.copy_selected_sequences)
        outer.addWidget(self.table, 1)

        status_row = QHBoxLayout()
        self.status_label = QLabel("Add chains or import a FASTA file to begin.")
        self.status_label.setWordWrap(True)
        status_row.addWidget(self.status_label, 1)
        outer.addLayout(status_row)
        self._refresh_reference_combo()
        self.set_column_width(self.column_width)

    def _status(self, message, *, log=False):
        self.status_label.setText(message)
        if self.owner.active_view is self:
            self.session.logger.status(message)
        if log:
            self.session.logger.info(message)

    def _alignment_selection(self, top, bottom, start, stop, *, include_labels=False):
        from Qt.QtCore import QItemSelection

        model = self.table_model
        first, last = sorted((start, stop))
        cells = QItemSelection()
        while first <= last:
            end = min(last, first + self.layout.span - first % self.layout.span - 1)
            left = model.residue_index(top, first)
            if include_labels:
                left = model.index(left.row(), 0)
            cells.select(left, model.residue_index(bottom, end))
            first = end + 1
        return cells

    def _select_sequence_rows(self, index, modifiers):
        from Qt.QtCore import QItemSelectionModel, Qt

        flags = QItemSelectionModel.SelectionFlag
        selection = self.table.selectionModel()
        row = self.layout.row(index.row())
        anchor = row
        if modifiers & Qt.KeyboardModifier.ShiftModifier:
            anchor = next((i for i, r in enumerate(self.workspace.rows)
                           if r.row_id == self.table.row_anchor), row)
        else:
            self.table.row_anchor = self.workspace.rows[row].row_id
        selection.setCurrentIndex(index, flags.NoUpdate)
        mode = flags.ClearAndSelect
        if modifiers & Qt.KeyboardModifier.ControlModifier:
            mode = flags.Deselect if selection.isSelected(index) else flags.Select
        cells = self._alignment_selection(min(anchor, row), max(anchor, row),
                                          0, self.layout.width - 1, include_labels=True)
        selection.select(cells, mode)

    def _start_ruler_selection(self, index, modifiers):
        from Qt.QtCore import QItemSelectionModel, Qt

        model = self.table_model
        column = model.sequence_column(index)
        if column >= self.layout.width:
            return
        selection = self.table.selectionModel()
        flags = QItemSelectionModel.SelectionFlag
        anchor = selection.currentIndex()
        start = column
        if (modifiers & Qt.KeyboardModifier.ShiftModifier and anchor.isValid()
                and self.layout.row(anchor.row()) == -2
                and anchor.column() >= model.META_COLUMNS and not model.is_id(anchor.column())):
            start = model.sequence_column(anchor)
        else:
            selection.setCurrentIndex(index, flags.NoUpdate)
        base = selection.selection() if modifiers & Qt.KeyboardModifier.ControlModifier else None
        self._select_ruler_range(start, column, base)

    def _select_ruler_range(self, start, column, base):
        from Qt.QtCore import QItemSelectionModel

        self.table.ruler_drag = (start, column, base)
        flags = QItemSelectionModel.SelectionFlag
        cells = self._alignment_selection(0, self.layout.rows - 1, start, column)
        if base is not None:
            # Toggle against the selection before the press, not the previous drag frame.
            cells.merge(base, flags.Toggle)
        self.table.selectionModel().select(cells, flags.ClearAndSelect)

    def _selected_cells(self):
        """Return selection in stable row-ID/column coordinates."""
        selected = []
        for index in self.table.selectionModel().selectedIndexes():
            row_index = self._workspace_row_index(index.row())
            if row_index is not None:
                column = index.column()
                if column >= self.table_model.META_COLUMNS:
                    column = self.table_model.sequence_column(index) + self.table_model.META_COLUMNS
                selected.append((self.workspace.rows[row_index].row_id, column))
        whole = {row_id for row_id, column in selected if column < self.table_model.META_COLUMNS}
        return ([(row_id, 0) for row_id in whole]
                + [(row_id, column) for row_id, column in selected if row_id not in whole])

    def focus_find(self):
        self.find_edit.setFocus()
        self.find_edit.selectAll()

    def _reset_find(self, *_):
        self._find_index = -1
        self.find_count.clear()

    def find_motif(self, direction=1):
        from Qt.QtCore import QItemSelection, QItemSelectionModel
        from Qt.QtWidgets import QAbstractItemView

        motif = "".join(self.find_edit.text().upper().split()).replace("-", "")
        if not motif:
            self.focus_find()
            return
        hits = list(motif_hits(self.workspace.rows, motif))
        if not hits:
            self.find_count.setText("0/0")
            self._status("No matching residues.")
            return
        if self._find_index < 0:
            self._find_index = 0 if direction > 0 else len(hits) - 1
        else:
            self._find_index = (self._find_index + direction) % len(hits)
        i, start = hits[self._find_index]
        row = self.workspace.rows[i]
        column = row.sequence_index_to_column(start)
        first = self.table_model.residue_index(i, column)
        selection = QItemSelection()
        remaining = len(motif)
        for offset in range(column, len(row.aligned)):
            if row.aligned[offset] == "-":
                continue
            index = self.table_model.residue_index(i, offset)
            selection.select(index, index)
            remaining -= 1
            if not remaining:
                break
        self.table.selectionModel().select(selection, QItemSelectionModel.SelectionFlag.ClearAndSelect)
        self.table.scrollTo(first, QAbstractItemView.ScrollHint.PositionAtCenter)
        self.find_count.setText("%d/%d" % (self._find_index + 1, len(hits)))
        self._status("%s · residues %d–%d" % (row.name, start + 1, start + len(motif)))

    def selected_sequence_text(self):
        """Return selected aligned characters, one line per sequence row."""
        columns_by_row = defaultdict(set)
        whole_rows = set()
        for index in self.table.selectionModel().selectedIndexes():
            row_index = self._workspace_row_index(index.row())
            if row_index is None:
                continue
            row_id = self.workspace.rows[row_index].row_id
            if index.column() < self.table_model.META_COLUMNS:
                whole_rows.add(row_id)
            else:
                columns_by_row[row_id].add(
                    self.table_model.sequence_column(index)
                )
        lines = []
        for row in self.workspace.rows:
            if row.row_id in whole_rows:
                text = row.aligned
            else:
                text = "".join(
                    row.aligned[column]
                    for column in sorted(columns_by_row.get(row.row_id, ()))
                    if column < len(row.aligned)
                )
            if text:
                lines.append(text)
        return "\n".join(lines)

    def copy_selected_sequences(self):
        from Qt.QtWidgets import QApplication

        text = self.selected_sequence_text()
        if not text:
            self._status("Select sequence letters or sequence rows to copy.")
            return
        QApplication.clipboard().setText(text)
        count = text.count("\n") + 1
        self._status(
            "Copied selected sequence text from %d row%s."
            % (count, "" if count == 1 else "s")
        )

    def _restore_selected_cells(self, selected):
        if not selected:
            return
        from Qt.QtCore import QItemSelectionModel

        select_flag = _qt_value(QItemSelectionModel, "Select", "SelectionFlag.Select")
        row_by_id = {row.row_id: i for i, row in enumerate(self.workspace.rows)}
        selection = self.table.selectionModel()
        self._updating_selection = True
        try:
            for row_id, column in selected:
                row = row_by_id.get(row_id)
                if row is None or not self.layout.span:
                    continue
                offset = column - self.table_model.META_COLUMNS
                if offset < 0:
                    cells = self._alignment_selection(row, row, 0, self.layout.width - 1,
                                                      include_labels=True)
                    selection.select(cells, select_flag)
                elif offset < self.layout.width:
                    selection.select(self.table_model.residue_index(row, offset), select_flag)
        finally:
            self._updating_selection = False

    def _meta_resized(self, section, old, size):
        if 0 <= section < len(self.meta_widths) and size > 0:
            self.meta_widths[section] = size
            self.reflow_timer.start(0)

    def _reflow(self, *, force=False, preserve_selection=True):
        available = self.table.viewport().width() - sum(self.meta_widths) - ID_WIDTH
        layout = Layout(len(self.workspace.rows), len(self.consensus),
                        max(1, available // self.column_width), self.show_consensus,
                        self.wrap_checkbox.isChecked(),
                        self.cdr_action.isChecked() and any(self.cdr_regions))
        if not force and layout == self.layout:
            return
        selected = self._selected_cells() if preserve_selection else []
        self.table.ruler_drag = None
        self.table.row_press = None
        self.table.clearSpans()
        self.table.setColumnWidth(self.table_model.columnCount() - 1, self.column_width)
        self.table_model.reset(layout)
        self.table.setColumnWidth(self.table_model.columnCount() - 1, ID_WIDTH)
        if layout.cdr:
            self._span_cdr_blocks()
        self._restore_selected_cells(selected)

    def _span_cdr_blocks(self):
        from itertools import groupby
        for start in range(0, self.layout.width, self.layout.span):
            y = start // self.layout.span * self.layout.stride + int(self.layout.wrap)
            x = self.table_model.META_COLUMNS
            for region, group in groupby(self.cdr_regions[start:start + self.layout.span]):
                size = sum(1 for _ in group)
                if region and size > 1:
                    self.table.setSpan(y, x, 1, size)
                x += size

    def _reference_changed(self, *_):
        reference = self.reference_row()
        self.identities = [
            identity(row.aligned, reference.aligned) if reference else 0
            for row in self.workspace.rows
        ]
        self.table.viewport().update()

    def _update_columns(self):
        self.consensus = self.workspace.consensus()
        self.cdr_regions = self._cdr_regions()
        self._reference_changed()
        self._reset_find()

    def _refresh(self, *, preserve_selection=False):
        if self._edit_generation != self.workspace.generation:
            self._clear_edit_history()
        self._refresh_reference_combo()
        self._update_columns()
        self.empty_banner.setVisible(not self.workspace.rows)
        self._reflow(force=True, preserve_selection=preserve_selection)

    def toggle_floating(self):
        self.tool_window.floating = not self.tool_window.floating

    def set_consensus_visible(self, visible):
        self.show_consensus = bool(visible)
        self._reflow()

    def set_numbers_hidden(self, hidden):
        self.show_numbering = not bool(hidden)
        self._update_row_height()
        self.table.viewport().update()

    def _update_row_height(self):
        font_pixels = self._scaled_font_pixels()
        if self.show_numbering:
            height = max(10, round(font_pixels * 2.1))
        else:
            height = max(14, round(self.column_width * 1.35))
        self.table.verticalHeader().setDefaultSectionSize(height)

    def _scaled_font_pixels(self):
        return max(4, round(self.column_width * 0.78))

    def set_column_width(self, pixels):
        self.column_width = int(pixels)
        header = self.table.horizontalHeader()
        widths = self.meta_widths.copy()
        header.setDefaultSectionSize(self.column_width)
        for i, width in enumerate(widths):
            header.resizeSection(i, width)
        font = self.table.font()
        font.setPixelSize(self._scaled_font_pixels())
        self.table.setFont(font)
        self._update_row_height()
        self._refresh(preserve_selection=True)

    def set_picture_scale(self, scale):
        self.picture_scale = max(1, min(4, int(scale)))

    def _apply_changed(self, index):
        self.apply_to = self.apply_combo.itemData(index)
        self.table.viewport().update()

    def consensus_color(self, column):
        """Only Colors controls the consensus; Apply to filters sequence rows."""
        if column >= len(self.consensus) or self.consensus[column] == "-":
            return None
        if self.workspace.color_mode == "residue":
            return self.palette.color(self.consensus[column])
        return CDR_COLORS.get(self.cdr_regions[column])

    def _cdr_regions(self):
        counts = defaultdict(Counter)
        for row in self.workspace.rows:
            annotations = row.annotations.get(self.workspace.scheme)
            if not annotations:
                continue
            columns = (i for i, symbol in enumerate(row.aligned) if symbol != "-")
            for column, annotation in zip(columns, annotations):
                if annotation:
                    counts[column][annotation.region] += 1
        result = [None] * len(self.consensus)
        for column, regions in counts.items():
            region, count = regions.most_common(1)[0]
            if count * 2 > regions.total() and region in CDR_COLORS:
                result[column] = region
        return result

    def residue_color(self, row, column):
        index = row.column_to_sequence_index(column)
        if index is None:
            return None
        if index in row.highlights:
            return row.highlights[index]
        if self.apply_to == "none":
            return None
        symbol = row.aligned[column]
        if self.apply_to == "consensus" and self.consensus[column] == symbol:
            return None
        if self.apply_to == "reference":
            reference = self.reference_row()
            if reference and reference.aligned[column:column + 1] == symbol:
                return None
        if self.workspace.color_mode == "cdr":
            annotation = row.annotation_at_column(self.workspace.scheme, column)
            return CDR_COLORS.get(annotation.region) if annotation else None
        return self.palette.color(symbol)

    def choose_highlight(self):
        from Qt.QtWidgets import QColorDialog
        color = QColorDialog.getColor(parent=self.table)
        if color.isValid():
            self.paint_selected(color.name())

    def paint_selected(self, color):
        selected = defaultdict(set)
        for row_id, column in self._selected_cells():
            selected[row_id].add(column - self.table_model.META_COLUMNS)
        count = 0
        for row in self.workspace.rows:
            columns = selected.get(row.row_id)
            if not columns:
                continue
            indices = (range(len(row.sequence)) if min(columns) < 0 else
                       (row.column_to_sequence_index(c) for c in columns))
            for i in indices:
                if i is not None:
                    if color:
                        row.highlights[i] = color
                    else:
                        row.highlights.pop(i, None)
                    count += 1
        self.table.viewport().update()
        self._status("Updated %d residues." % count if count else "Select residues to paint.")

    def clear_highlights(self):
        for row in self.workspace.rows:
            row.highlights.clear()
        self.table.viewport().update()

    def reference_row(self):
        row_id = self.reference_combo.currentData() if hasattr(self, "reference_combo") else None
        return next((row for row in self.workspace.rows if row.row_id == row_id), None)

    def _refresh_reference_combo(self):
        if not hasattr(self, "reference_combo"):
            return
        selected = self.reference_combo.currentData()
        self.reference_combo.blockSignals(True)
        self.reference_combo.clear()
        for row in self.workspace.rows:
            self.reference_combo.addItem(row.name, row.row_id)
        index = self.reference_combo.findData(selected)
        self.reference_combo.setCurrentIndex(index if index >= 0 else (0 if self.workspace.rows else -1))
        self.reference_combo.blockSignals(False)

    def _workspace_row_index(self, view_row):
        if not 0 <= view_row < self.layout.height:
            return None
        row = self.layout.row(view_row)
        return row if 0 <= row < len(self.workspace.rows) else None

    def add_chains(self, chains, *, realign=True):
        added = 0
        for chain in chains:
            structure = chain.structure
            sequence = (
                chain.ungapped()
                if hasattr(chain, "ungapped")
                else chain.characters.replace("-", "")
            )
            residues = list(getattr(chain, "residues", ()))
            name = "%s/%s" % (
                getattr(structure, "name", structure.id_string),
                chain.chain_id,
            )
            _, was_added = self.workspace.add_row(
                name,
                sequence,
                source=RowSource.STRUCTURE,
                model_id=structure.id_string,
                chain_id=chain.chain_id,
                chain=chain,
                residues=residues,
            )
            added += int(was_added)
        self._refresh()
        self._status("Added %d chain%s." % (added, "" if added == 1 else "s"))
        if added:
            self.number_rows()
        return added

    def add_selected_chains(self):
        selected = []
        try:
            from chimerax.atomic import AtomicStructure

            structures = self.session.models.list(type=AtomicStructure)
        except Exception:
            structures = []
        for structure in structures:
            for chain in structure.chains:
                try:
                    if any(
                        bool(residue.atoms.selecteds.any())
                        for residue in chain.existing_residues
                    ):
                        selected.append(chain)
                except Exception:
                    pass
        if not selected:
            self._status("No selected protein chains were found.")
            return
        self.add_chains(selected)

    def show_chain_picker(self):
        from chimerax.atomic import AtomicStructure
        from Qt.QtWidgets import (
            QDialog,
            QDialogButtonBox,
            QListWidget,
            QListWidgetItem,
            QVBoxLayout,
        )

        dialog = QDialog(self.tool_window.ui_area)
        dialog.setWindowTitle("Add Open Chains")
        layout = QVBoxLayout(dialog)
        listing = QListWidget()
        from Qt.QtWidgets import QAbstractItemView

        listing.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        for structure in self.session.models.list(type=AtomicStructure):
            for chain in structure.chains:
                item = QListWidgetItem(
                    "#%s  %s / %s  (%d aa)"
                    % (
                        structure.id_string,
                        structure.name,
                        chain.chain_id,
                        len(chain.ungapped()),
                    )
                )
                item.setData(256, chain)
                listing.addItem(item)
        layout.addWidget(listing)
        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        buttons.accepted.connect(dialog.accept)
        buttons.rejected.connect(dialog.reject)
        layout.addWidget(buttons)
        if dialog.exec():
            self.add_chains([item.data(256) for item in listing.selectedItems()])

    def import_fasta(self, path):
        records = parse_fasta(Path(path).read_text(encoding="utf-8"))
        for name, sequence in records:
            self.workspace.add_row(name, sequence)
        self._refresh()
        self._status(
            "Imported %d sequence%s from %s."
            % (len(records), "" if len(records) == 1 else "s", Path(path).name)
        )
        self.number_rows()

    def import_fasta_dialog(self):
        from Qt.QtWidgets import QFileDialog

        path, _ = QFileDialog.getOpenFileName(
            self.tool_window.ui_area,
            "Import FASTA",
            "",
            "FASTA (*.fa *.fasta *.faa);;All files (*)",
        )
        if path:
            try:
                self.import_fasta(path)
            except Exception as error:
                self._status("Could not import FASTA: %s" % error, log=True)

    def export_alignment(self, path):
        if not self.workspace.rows:
            raise ValueError("the alignment has no sequence rows")
        from .workspace import alignment_fasta

        output = Path(path)
        output.write_text(alignment_fasta(self.workspace.rows), encoding="utf-8")
        self._status(
            "Exported %d aligned sequence%s to %s."
            % (
                len(self.workspace.rows),
                "" if len(self.workspace.rows) == 1 else "s",
                output.name,
            )
        )
        return output

    def export_alignment_dialog(self):
        from Qt.QtWidgets import QFileDialog

        path, _ = QFileDialog.getSaveFileName(
            self.tool_window.ui_area,
            "Export Alignment",
            "antibody_alignment.fasta",
            "Aligned FASTA (*.fasta *.fa *.faa);;All files (*)",
        )
        if path:
            try:
                self.export_alignment(path)
            except (OSError, ValueError) as error:
                self._status("Could not export alignment: %s" % error, log=True)

    def export_picture(self, path):
        if not self.workspace.rows:
            raise ValueError("the alignment has no sequence rows")
        from Qt.QtCore import QPoint, Qt
        from Qt.QtGui import QColor, QImage, QPainter

        table = self.table
        width = (
            sum(table.columnWidth(column) for column in range(self.table_model.columnCount()))
            + table.frameWidth() * 2
        )
        height = (
            table.horizontalHeader().height()
            + sum(table.rowHeight(row) for row in range(self.table_model.rowCount()))
            + table.frameWidth() * 2
        )
        scale = self.picture_scale
        output_width, output_height = width * scale, height * scale
        if (
            output_width > 32767
            or output_height > 32767
            or output_width * output_height > 200_000_000
        ):
            raise ValueError(
                "the full alignment image is too large; reduce Picture scale, Cell width, "
                "or hide numbering"
            )

        old_size = table.size()
        old_horizontal_policy = table.horizontalScrollBarPolicy()
        old_vertical_policy = table.verticalScrollBarPolicy()
        scroll_off = _qt_value(Qt, "ScrollBarAlwaysOff", "ScrollBarPolicy.ScrollBarAlwaysOff")
        try:
            table.setHorizontalScrollBarPolicy(scroll_off)
            table.setVerticalScrollBarPolicy(scroll_off)
            table.resize(width, height)
            image = QImage(
                output_width,
                output_height,
                _qt_value(QImage, "Format_ARGB32", "Format.Format_ARGB32"),
            )
            image.fill(QColor("white"))
            painter = QPainter(image)
            try:
                painter.scale(scale, scale)
                table.render(painter, QPoint())
            finally:
                painter.end()
        finally:
            table.resize(old_size)
            table.setHorizontalScrollBarPolicy(old_horizontal_policy)
            table.setVerticalScrollBarPolicy(old_vertical_policy)

        output = Path(path)
        suffix = output.suffix.lower()
        image_format = "JPEG" if suffix in (".jpg", ".jpeg") else "PNG"
        quality = 95 if image_format == "JPEG" else -1
        if not image.save(str(output), image_format, quality):
            raise OSError("Qt could not write %s" % output)
        self._status(
            "Exported alignment picture (%d × %d px, %d× quality) to %s."
            % (output_width, output_height, scale, output.name)
        )
        return output

    def export_picture_dialog(self):
        from Qt.QtWidgets import QFileDialog

        path, _ = QFileDialog.getSaveFileName(
            self.tool_window.ui_area,
            "Export Alignment Picture",
            "antibody_alignment.png",
            "PNG image (*.png);;JPEG image (*.jpg *.jpeg)",
        )
        if path:
            try:
                self.export_picture(path)
            except (OSError, ValueError) as error:
                self._status("Could not export picture: %s" % error, log=True)

    def remove_selected_rows(self):
        selected_rows = sorted(
            {
                row
                for index in self.table.selectionModel().selectedIndexes()
                if (row := self._workspace_row_index(index.row())) is not None
            }
        )
        ids = [self.workspace.rows[index].row_id for index in selected_rows]
        self.workspace.remove(ids)
        self._refresh()
        self._status("Removed %d row%s." % (len(ids), "" if len(ids) == 1 else "s"))
        if ids and len(self.workspace.rows) > 1:
            self.realign()

    def duplicate_selected_rows(self):
        row_ids = []
        for index in self.table.selectionModel().selectedIndexes():
            row_index = self._workspace_row_index(index.row())
            if row_index is not None:
                row_id = self.workspace.rows[row_index].row_id
                if row_id not in row_ids:
                    row_ids.append(row_id)
        duplicated = self.workspace.duplicate(row_ids)
        if not duplicated:
            self._status("Select one or more sequence rows to duplicate.")
            return
        self._refresh()
        selected = [(row.row_id, 0) for row in duplicated]
        self._restore_selected_cells(selected)
        self._status(
            "Duplicated %d sequence%s in place."
            % (len(duplicated), "" if len(duplicated) == 1 else "s")
        )

    def sort_by_identity(self):
        self.sort_rows("Identity", descending=True)

    def sort_rows(self, field, descending=False):
        reference = self.reference_row()
        rows = self.workspace.rows
        if not rows:
            return
        selected = self._selected_cells()
        scores = {row.row_id: score for row, score in zip(rows, self.identities)}
        keys = {
            "Sequence name": lambda row: row.name.casefold(),
            "Chain type": lambda row: (row.chain_type or "").casefold(),
            "Source": lambda row: _source_label(row).casefold(),
            "Identity": lambda row: scores[row.row_id],
            "Sequence length": lambda row: len(row.sequence),
        }
        rows.sort(key=keys[field], reverse=descending)
        if field == "Identity":
            rows.sort(key=lambda row: row is not reference)
        elif field == "Chain type":
            rows.sort(key=lambda row: not row.chain_type)
        self._refresh()
        self._restore_selected_cells(selected)
        self._status("Sorted by %s (%s)." % (field.lower(), "descending" if descending else "ascending"))

    def _header_context_menu(self, point):
        from Qt.QtWidgets import QMenu

        header = self.table.horizontalHeader()
        section = header.logicalIndexAt(point)
        if section < 0 or not self.workspace.rows:
            return
        primary = None
        if section < self.table_model.META_COLUMNS:
            primary = SORT_FIELDS[section]
        elif self.table_model.is_id(section):
            primary = "Identity"

        menu = QMenu(header)

        def add_directions(parent, field):
            labels = ("A → Z", "Z → A")
            if field == "Identity":
                labels = ("Lowest first", "Highest first")
            elif field == "Sequence length":
                labels = ("Shortest first", "Longest first")
            for descending, label in enumerate(labels):
                parent.addAction(label).triggered.connect(
                    lambda checked=False, reverse=bool(descending): self.sort_rows(field, reverse)
                )

        if primary:
            menu.addSection("Sort by " + primary.lower())
            add_directions(menu, primary)
            menu.addSeparator()
        menu.addSection("Sort by")
        for field in SORT_FIELDS:
            if field != primary:
                add_directions(menu.addMenu(field), field)
        menu.aboutToHide.connect(menu.deleteLater)
        menu.popup(header.viewport().mapToGlobal(point))

    def copy_sequences_to(self, target=None):
        selected_ids = {row_id for row_id, _ in self._selected_cells()}
        rows = [row for row in self.workspace.rows if row.row_id in selected_ids]
        if not rows or target is self or (target is not None and target.closed):
            return
        new_tab = target is None
        if new_tab:
            workspace = AlignmentWorkspace()
            workspace.scheme = self.workspace.scheme
            workspace.color_mode = self.workspace.color_mode
            target = self.owner.new_tab(workspace=workspace, palette=self.palette)
        added = target.workspace.copy_rows_from(rows)
        if not added:
            self._status("The selected chains are already in the destination tab.")
            return
        target._refresh()
        if new_tab:
            reference = self.reference_row()
            for source, clone in zip(rows, added):
                if source is reference:
                    target.reference_combo.setCurrentIndex(target.reference_combo.findData(clone.row_id))
                    break
        self.owner.tabs.setCurrentWidget(target.page)
        target._restore_selected_cells([(row.row_id, 0) for row in added])
        first = len(target.workspace.rows) - len(added)
        y, _ = target.layout.cell(first, 0)
        target.table.scrollTo(target.table_model.index(y, 0))
        message = "Copied %d sequence(s)." % len(added)
        if len(added) < len(rows):
            message += " Skipped %d existing chain(s)." % (len(rows) - len(added))
        target._status(message)

    def _context_menu(self, point):
        from Qt.QtCore import QItemSelectionModel
        from Qt.QtWidgets import QMenu

        index = self.table.indexAt(point)
        i = self._workspace_row_index(index.row())
        if i is None:
            return
        row = self.workspace.rows[i]
        if self.table_model.is_id(index.column()):
            index = self.table_model.index(index.row(), 0)
        selection = self.table.selectionModel()
        flags = QItemSelectionModel.SelectionFlag
        if index.column() < self.table_model.META_COLUMNS and not selection.isSelected(index):
            from Qt.QtCore import Qt
            self._select_sequence_rows(index, Qt.KeyboardModifier.NoModifier)
        else:
            selection.setCurrentIndex(index, flags.NoUpdate if selection.isSelected(index)
                                      else flags.ClearAndSelect)
        menu = QMenu(self.table)
        menu.addAction("Set as reference").triggered.connect(
            lambda: self.reference_combo.setCurrentIndex(self.reference_combo.findData(row.row_id))
        )
        menu.addAction(self.sort_action)
        menu.addSeparator()
        menu.addAction("Copy").triggered.connect(self.copy_selected_sequences)
        destinations = menu.addMenu("Copy sequences to")
        destinations.addAction("New tab").triggered.connect(lambda: self.copy_sequences_to())
        tabs = self.owner.tabs
        if tabs.count() > 1:
            destinations.addSeparator()
        for tab in range(tabs.count()):
            page = tabs.widget(tab)
            if page is self.page:
                continue
            target = self.owner._views[page]
            destinations.addAction(tabs.tabText(tab)).triggered.connect(
                lambda checked=False, view=target: self.copy_sequences_to(view)
            )
        menu.addAction("Paint selected…").triggered.connect(self.choose_highlight)
        menu.addAction("Clear highlights").triggered.connect(lambda: self.paint_selected(None))
        menu.addAction("Select in structure").triggered.connect(
            lambda: self._table_selection_changed(include_rows=True)
        )
        menu.addSeparator()
        menu.addAction(self.edit_mode)
        menu.addAction("Duplicate").triggered.connect(self.duplicate_selected_rows)
        menu.addAction("Remove").triggered.connect(self.remove_selected_rows)
        menu.aboutToHide.connect(menu.deleteLater)
        menu.popup(self.table.viewport().mapToGlobal(point))

    def _toggle_edit(self, enabled):
        self.edit_style.setVisible(enabled)
        self.table.setFocus()
        self._status(
            "Edit: type or paste residues, Space inserts a gap, Delete removes a column, "
            "Esc exits. Sequence changes detach the row from its structure."
            if enabled else "Sequence editing off."
        )

    def _edit_key(self, event):
        from Qt.QtCore import Qt
        from Qt.QtGui import QKeySequence
        from Qt.QtWidgets import QApplication

        key = event.key()
        if key == Qt.Key.Key_Escape:
            self.edit_mode.setChecked(False)
            return True
        if event.matches(QKeySequence.StandardKey.Undo):
            self.undo_sequence()
            return True
        if event.matches(QKeySequence.StandardKey.Redo):
            self.redo_sequence()
            return True
        index = self.table.currentIndex()
        i = self._workspace_row_index(index.row())
        if (i is None or index.column() < self.table_model.META_COLUMNS
                or self.table_model.is_id(index.column())):
            return False
        column = self.table_model.sequence_column(index)
        insert = self.edit_style.currentIndex() == 1
        if event.matches(QKeySequence.StandardKey.Paste):
            text = "".join(QApplication.clipboard().text().split()).upper()
            if not text:
                return True
        elif event.modifiers() & ~Qt.KeyboardModifier.ShiftModifier:
            return False
        elif key in (Qt.Key.Key_Delete, Qt.Key.Key_Backspace):
            if key == Qt.Key.Key_Backspace:
                column -= 1
            text = ""
            insert = False
        elif key == Qt.Key.Key_Space:
            text, insert = "-", True
        elif key in (Qt.Key.Key_Left, Qt.Key.Key_Right):
            target = column + (1 if key == Qt.Key.Key_Right else -1)
            if 0 <= target < len(self.workspace.rows[i].aligned):
                self.table.setCurrentIndex(self.table_model.residue_index(i, target))
            return True
        else:
            text = event.text().upper()
            if not text or not (text.isalpha() or text in ("-", "*", ".")):
                return False
        self.edit_sequence(i, column, text, insert=insert)
        return True

    def _edit_state(self, row, column):
        saved = copy(row)
        saved.highlights = row.highlights.copy()
        return saved, column, {r.row_id: r.aligned for r in self.workspace.rows}

    def _clear_edit_history(self):
        self._undo_edits.clear()
        self._redo_edits.clear()
        self.undo_edit.setEnabled(False)
        self.redo_edit.setEnabled(False)
        self._edit_generation = self.workspace.generation

    def edit_sequence(self, i, column, text, *, insert=False):
        row = self.workspace.rows[i]
        if not self.edit_mode.isChecked() or not 0 <= column < len(row.aligned):
            return False
        before = self._edit_state(row, column)
        stop = column if insert else min(len(row.aligned), column + max(1, len(text)))
        try:
            row.edit_range(column, stop, text)
        except ValueError as error:
            self._status(str(error))
            return False
        if row.aligned != before[0].aligned:
            # Consume trailing alignment padding before extending other rows.
            width = max(len(row.aligned.rstrip("-")), len(before[0].aligned))
            row.aligned = row.aligned[:width]
            width = max(len(r.aligned) for r in self.workspace.rows)
            for other in self.workspace.rows:
                other.aligned = other.aligned.ljust(width, "-")
            self._undo_edits.append(before)
            del self._undo_edits[:-100]
            self._redo_edits.clear()
            self._finish_edit(row, column + len(text))
        else:
            self._edit_cursor(i, column + len(text))
        return True

    def _edit_cursor(self, i, column):
        column = min(column, len(self.workspace.rows[i].aligned) - 1)
        self.table.setCurrentIndex(self.table_model.residue_index(i, column))

    def _finish_edit(self, row, column):
        self.workspace.generation += 1
        self._edit_generation = self.workspace.generation
        self.undo_edit.setEnabled(bool(self._undo_edits))
        self.redo_edit.setEnabled(bool(self._redo_edits))
        self._refresh()
        i = next(i for i, r in enumerate(self.workspace.rows) if r is row)
        self._edit_cursor(i, column)
        self._status("%s · %d residues%s" % (
            row.name, len(row.sequence), " · detached" if row.detached else ""
        ))

    def _restore_edit(self, source, destination):
        if not source or self._edit_generation != self.workspace.generation:
            return
        saved, column, aligned = source.pop()
        row = next(r for r in self.workspace.rows if r.row_id == saved.row_id)
        current = self.table.currentIndex()
        cursor = column
        i = self._workspace_row_index(current.row())
        if (i is not None and self.workspace.rows[i] is row
                and current.column() >= self.table_model.META_COLUMNS
                and not self.table_model.is_id(current.column())):
            cursor = self.table_model.sequence_column(current)
        destination.append(self._edit_state(row, cursor))
        row.__dict__.update(vars(saved))
        for other in self.workspace.rows:
            other.aligned = aligned[other.row_id]
        self._finish_edit(row, column)

    def undo_sequence(self):
        self._restore_edit(self._undo_edits, self._redo_edits)

    def redo_sequence(self):
        self._restore_edit(self._redo_edits, self._undo_edits)

    def remove_rows(self, row_ids, *, realign=True):
        before = len(self.workspace.rows)
        self.workspace.remove(row_ids)
        removed = before - len(self.workspace.rows)
        self._refresh()
        self._status("Removed %d row%s." % (removed, "" if removed == 1 else "s"))
        if removed and realign and len(self.workspace.rows) > 1:
            self.realign()
        return removed

    def move_selected_rows(self, direction):
        selected_cells = self._selected_cells()
        selected = sorted(
            {
                row
                for index in self.table.selectionModel().selectedIndexes()
                if (row := self._workspace_row_index(index.row())) is not None
            }
        )
        if not selected:
            return
        rows = self.workspace.rows
        order = selected if direction < 0 else list(reversed(selected))
        moved = False
        for index in order:
            target = index + direction
            if target < 0 or target >= len(rows) or target in selected:
                continue
            rows[index], rows[target] = rows[target], rows[index]
            moved = True
        if moved:
            self.workspace.generation += 1
            self._refresh()
            self._restore_selected_cells(selected_cells)
            self._status("Reordered alignment rows.")

    def move_rows_to(self, row_ids, destination):
        """Move dragged rows before *destination*, retaining their order and selection."""
        selected = self._selected_cells()
        wanted = set(row_ids)
        moving = [row for row in self.workspace.rows if row.row_id in wanted]
        if not moving:
            return False
        destination = max(0, min(int(destination), len(self.workspace.rows)))
        destination -= sum(
            1 for index, row in enumerate(self.workspace.rows)
            if index < destination and row.row_id in wanted
        )
        remaining = [row for row in self.workspace.rows if row.row_id not in wanted]
        new_rows = remaining[:destination] + moving + remaining[destination:]
        if new_rows == self.workspace.rows:
            return False
        self.workspace.rows[:] = new_rows
        self.workspace.generation += 1
        self._refresh()
        self._restore_selected_cells(selected)
        self._status("Reordered alignment rows.")
        return True

    def set_scheme(self, scheme):
        if scheme not in VALID_SCHEMES:
            raise ValueError("scheme must be one of %s" % ", ".join(VALID_SCHEMES))
        self.workspace.scheme = scheme
        self.workspace.generation += 1
        self._refresh()
        self._status("Showing %s antibody numbering." % scheme.upper())
        if any(not row.annotations for row in self.workspace.rows):
            self.number_rows()
        elif len(self.workspace.rows) > 1:
            self.realign()

    def set_color_mode(self, mode):
        if mode not in ("residue", "cdr"):
            raise ValueError("color mode must be residue or cdr")
        self.workspace.color_mode = mode
        self.table.viewport().update()

    def load_palette(self, path):
        self.palette = AminoPalette.from_file(path)
        self.table.viewport().update()
        self._status("Loaded residue palette %s." % Path(path).name)

    def load_palette_dialog(self):
        from Qt.QtWidgets import QFileDialog

        path, _ = QFileDialog.getOpenFileName(
            self.tool_window.ui_area,
            "Load amino-acid palette",
            "",
            "MSA palette (*.csmsa);;All files (*)",
        )
        if path:
            try:
                self.load_palette(path)
            except (OSError, PaletteError) as error:
                self._status("Could not load palette: %s" % error, log=True)

    def realign(self, method="numbering"):
        if len(self.workspace.rows) < 2:
            self._status("At least two sequences are required for multiple alignment.")
            return
        self._alignment_request += 1
        request = self._alignment_request
        generation = self.workspace.generation
        rows = list(self.workspace.rows)
        if method in ("fit", "current"):
            from .structural import structure_alignment

            try:
                result = structure_alignment(
                    self.session, rows, self.reference_row(), fit=method == "fit"
                )
                self.workspace.apply_alignment(result, generation)
            except Exception as error:
                self._status("Structural alignment failed: %s" % error, log=True)
                return
            self._alignment_mode = method
            self._clear_edit_history()
            self._refresh()
            self._status("Structurally aligned %d chains." % len(rows))
            return
        self._alignment_mode = method
        scheme = self.workspace.scheme
        has_numbering = method == "numbering" and any(
            any(row.annotations.get(scheme, ()))
            for row in rows
        )
        self._status(
            "Aligning antibody residues by %s positions…" % scheme.upper()
            if has_numbering
            else "Running local progressive alignment…"
        )

        def operation():
            from .local_alignment import numbering_align, progressive_align

            with self._alignment_lock:
                if has_numbering:
                    return numbering_align(rows, scheme)
                sequences = {str(row.row_id): row.sequence for row in rows}
                return progressive_align(sequences)

        self._run_async(
            operation,
            lambda result, error: self._alignment_finished(generation, result, error)
            if request == self._alignment_request else None,
        )

    def _alignment_finished(self, generation, result, error):
        if error:
            self._status(
                "Local alignment failed: %s. Existing alignment was retained." % error,
                log=True,
            )
            return
        try:
            applied = self.workspace.apply_alignment(result, generation)
        except Exception as caught:
            self._status("Invalid local alignment result: %s" % caught, log=True)
            return
        if not applied:
            self._status("Discarded an obsolete alignment result.")
            return
        self._clear_edit_history()
        self._refresh()
        self._status("Locally aligned %d sequences." % len(self.workspace.rows))

    def number_rows(self):
        if not self.workspace.rows:
            return
        self._alignment_mode = "numbering"
        named = {str(row.row_id): row.sequence for row in self.workspace.rows}
        generation = self.workspace.generation
        self._status("Applying antibody numbering…")

        def operation():
            with self.owner._numbering_lock:
                if self.owner._numbering_engine is None:
                    from .numbering import NumberingEngine

                    self.owner._numbering_engine = NumberingEngine()
                return self.owner._numbering_engine.number(named)

        self._run_async(
            operation,
            lambda result, error: self._numbering_finished(generation, result, error),
        )

    def _numbering_finished(self, generation, result, error):
        if generation != self.workspace.generation:
            return
        if error:
            for row in self.workspace.rows:
                row.numbering_error = str(error)
            self._refresh()
            self._status("Antibody numbering unavailable: %s" % error, log=True)
            if len(self.workspace.rows) > 1 and self._alignment_mode == "numbering":
                self.realign()
            return
        annotations, metadata = result
        for row in self.workspace.rows:
            key = str(row.row_id)
            row.annotations = annotations.get(key, {})
            row.chain_type, row.numbering_error = metadata.get(key, (None, "No result"))
        self._refresh()
        numbered = sum(not row.numbering_error for row in self.workspace.rows)
        self._status(
            "Numbered %d of %d sequences." % (numbered, len(self.workspace.rows))
        )
        if len(self.workspace.rows) > 1 and self._alignment_mode == "numbering":
            self.realign()

    def _run_async(self, operation, callback):
        def finish(result, error):
            self._async_jobs.discard(job)
            if not self.closed:
                callback(result, error)

        job = _AsyncCall(operation, finish)
        self._async_jobs.add(job)

    def _table_selection_changed(self, *_, include_rows=False):
        if self.closed or self._updating_selection or self.owner.active_view is not self:
            return
        residues = []
        for index in self.table.selectionModel().selectedIndexes():
            workspace_row = self._workspace_row_index(index.row())
            if workspace_row is None:
                continue
            row = self.workspace.rows[workspace_row]
            if index.column() < self.table_model.META_COLUMNS:
                if include_rows:
                    residues.extend(r for r in row.residues if r is not None and not r.deleted)
                continue
            residue = row.residue_at_column(self.table_model.sequence_column(index))
            if residue is not None and not getattr(residue, "deleted", False):
                residues.append(residue)
        self._updating_selection = True
        try:
            self.session.selection.clear()
            for residue in residues:
                residue.atoms.selected = True
            self.owner._pending_selection = frozenset(residues)
        finally:
            self._updating_selection = False

    def _structure_selection_changed(self, *_):
        if self._updating_selection:
            return
        self._updating_selection = True
        try:
            selection = self.table.selectionModel()
            selection.clearSelection()
            from Qt.QtCore import QItemSelectionModel

            select_flag = _qt_value(
                QItemSelectionModel, "Select", "SelectionFlag.Select"
            )
            for row_index, row in enumerate(self.workspace.rows):
                for sequence_index, residue in enumerate(row.residues):
                    if residue is None:
                        continue
                    try:
                        selected = bool(residue.atoms.selecteds.any())
                    except Exception:
                        selected = False
                    if selected:
                        column = row.sequence_index_to_column(sequence_index)
                        if column is not None:
                            index = self.table_model.residue_index(row_index, column)
                            selection.select(index, select_flag)
        finally:
            self._updating_selection = False

    def apply_colors_to_structures(self):
        from chimerax.atomic import concatenate
        from chimerax.core.colors import Color
        from chimerax.core.objects import Objects
        from chimerax.std_commands.color import color

        groups = defaultdict(list)
        for row in self.workspace.rows:
            if row.detached:
                continue
            for sequence_index, residue in enumerate(row.residues):
                if residue is None or getattr(residue, "deleted", False):
                    continue
                column = row.sequence_index_to_column(sequence_index)
                if column is not None:
                    hex_color = self.residue_color(row, column)
                    if hex_color:
                        groups[hex_color].append(residue)
        if not groups:
            self._status("No associated structure residues can be colored.")
            return
        with self.session.undo.aggregate("Color from Antibody MSA"):
            for hex_color, residues in groups.items():
                atoms = concatenate([residue.atoms for residue in residues])
                models = list({residue.structure for residue in residues})
                color(
                    self.session,
                    Objects(atoms=atoms, models=models),
                    Color(hex_color),
                    target="acs",
                    undo_name="Color from Antibody MSA",
                )
        self._status(
            "Colored associated structures using %s mode." % self.workspace.color_mode
        )

    def _models_removed(self, _trigger, models):
        # Undo must never reattach a previously edited row to a closed model.
        self._clear_edit_history()
        removed = set(models)
        changed = False
        for row in self.workspace.rows:
            chain = row.chain
            if chain is not None and getattr(chain, "structure", None) in removed:
                row.chain = None
                row.residues = []
                row.detached = True
                changed = True
        if changed:
            self._refresh()
            self._status("Closed structures were retained as detached sequence rows.")

    def snapshot(self):
        return {
            "version": 1,
            "workspace": self.workspace.snapshot(),
            "palette": self.palette.to_text(),
            "palette_name": self.palette.name,
            "show_consensus": self.show_consensus,
            "show_numbering": self.show_numbering,
            "column_width": self.column_width,
            "picture_scale": self.picture_scale,
            "apply_to": self.apply_to,
            "wrap": self.wrap_checkbox.isChecked(),
            "cdr_band": self.cdr_action.isChecked(),
            "meta_widths": self.meta_widths.copy(),
            "reference_row_id": self.reference_combo.currentData(),
        }

    @classmethod
    def restore(cls, owner, page, data):
        workspace = AlignmentWorkspace.restore(data.get("workspace", {}))
        from .numbering import refresh_workspace_regions

        refresh_workspace_regions(workspace)
        palette = AminoPalette.parse(
            data.get("palette", "AMINO\n*=#ffffff\n"),
            name=data.get("palette_name", "Restored"),
        )
        tool = cls(owner, page, workspace=workspace, palette=palette)
        tool.consensus_checkbox.setChecked(data.get("show_consensus", True))
        tool.hide_numbers_button.setChecked(not data.get("show_numbering", True))
        tool.scale_spin.setValue(data.get("column_width", 15))
        tool.wrap_checkbox.setChecked(data.get("wrap", True))
        tool.cdr_action.setChecked(data.get("cdr_band", True))
        for i, size in enumerate(data.get("meta_widths", ())):
            tool.table.setColumnWidth(i, size)
        tool.picture_scale_spin.setValue(data.get("picture_scale", 2))
        mode = data.get("apply_to", "reference" if data.get("hide_reference_colors") else "all")
        tool.apply_combo.setCurrentIndex(tool.apply_combo.findData(mode))
        reference_index = tool.reference_combo.findData(data.get("reference_row_id"))
        if reference_index >= 0:
            tool.reference_combo.setCurrentIndex(reference_index)
        tool._relink_restored_rows()
        return tool

    def _relink_restored_rows(self):
        try:
            from chimerax.atomic import AtomicStructure

            structures = self.session.models.list(type=AtomicStructure)
        except Exception:
            return
        by_id = {structure.id_string: structure for structure in structures}
        for row in self.workspace.rows:
            if row.source != RowSource.STRUCTURE:
                continue
            structure = by_id.get(row.model_id)
            if structure is None:
                row.detached = True
                continue
            matches = [
                chain for chain in structure.chains if chain.chain_id == row.chain_id
            ]
            if len(matches) == 1 and matches[0].ungapped() == row.sequence:
                row.chain = matches[0]
                row.residues = list(matches[0].residues)
                row.detached = False
            else:
                row.detached = True
        self._refresh()
