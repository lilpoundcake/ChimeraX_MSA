"""Dockable/floating Antibody MSA user interface."""

import threading
from collections import defaultdict
from pathlib import Path

from chimerax.core.tools import ToolInstance

from .palette import CDR_COLORS, AminoPalette, PaletteError
from .workspace import VALID_SCHEMES, AlignmentWorkspace, RowSource, parse_fasta


def _qt_value(container, legacy_name, scoped_name):
    value = getattr(container, legacy_name, None)
    if value is not None:
        return value
    scope_name, member_name = scoped_name.split(".")
    return getattr(getattr(container, scope_name), member_name)


class _AsyncCall:
    """Run a blocking operation and marshal its result back to Qt's GUI thread."""

    def __init__(self, parent, operation, callback):
        from Qt.QtCore import QObject, Signal

        class Signals(QObject):
            finished = Signal(object, object)

        self.signals = Signals(parent)
        self.signals.finished.connect(callback)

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
        background_role = _qt_value(Qt, "BackgroundRole", "ItemDataRole.BackgroundRole")
        foreground_role = _qt_value(Qt, "ForegroundRole", "ItemDataRole.ForegroundRole")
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
        move_action = _qt_value(Qt, "MoveAction", "DropAction.MoveAction")

        class Model(QAbstractTableModel):
            META_COLUMNS = 3

            def rowCount(self, parent=QModelIndex()):
                return (
                    0
                    if parent.isValid()
                    else len(tool.workspace.rows) + int(tool.show_consensus)
                )

            def columnCount(self, parent=QModelIndex()):
                if parent.isValid():
                    return 0
                width = max(
                    (len(row.aligned) for row in tool.workspace.rows), default=0
                )
                return self.META_COLUMNS + width

            def data(self, index, role=display_role):
                if not index.isValid():
                    return None
                column = index.column()
                if tool.show_consensus and index.row() == 0:
                    if role == display_role:
                        if column == 0:
                            return "Consensus"
                        if column < self.META_COLUMNS:
                            return ""
                        sequence = tool.workspace.consensus()
                        sequence_column = column - self.META_COLUMNS
                        return (
                            sequence[sequence_column]
                            if sequence_column < len(sequence)
                            else ""
                        )
                    if role == background_role and column >= self.META_COLUMNS:
                        sequence = tool.workspace.consensus()
                        sequence_column = column - self.META_COLUMNS
                        if sequence_column < len(sequence):
                            return QBrush(
                                QColor(tool.palette.color(sequence[sequence_column]))
                            )
                    if role == text_alignment_role:
                        return align_center
                    return None
                row_offset = int(tool.show_consensus)
                row = tool.workspace.rows[index.row() - row_offset]
                if role == display_role:
                    if column == 0:
                        return row.name
                    if column == 1:
                        return row.chain_type or "—"
                    if column == 2:
                        if row.detached:
                            return "Detached"
                        if row.numbering_error:
                            return "Unnumbered"
                        return row.source.value.title()
                    sequence_column = column - self.META_COLUMNS
                    return (
                        row.aligned[sequence_column]
                        if sequence_column < len(row.aligned)
                        else ""
                    )
                if column >= self.META_COLUMNS:
                    sequence_column = column - self.META_COLUMNS
                    symbol = (
                        row.aligned[sequence_column]
                        if sequence_column < len(row.aligned)
                        else ""
                    )
                    annotation = row.annotation_at_column(
                        tool.workspace.scheme, sequence_column
                    )
                    if role == background_role and symbol:
                        if (
                            tool.workspace.color_mode == "residue"
                            and tool.hide_reference_colors
                        ):
                            reference = tool.reference_row()
                            if (
                                reference is not None
                                and sequence_column < len(reference.aligned)
                                and reference.aligned[sequence_column] == symbol
                            ):
                                return QBrush(QColor("#ffffff"))
                        if tool.workspace.color_mode == "cdr":
                            if annotation and annotation.region in CDR_COLORS:
                                return QBrush(QColor(CDR_COLORS[annotation.region]))
                            return QBrush(QColor("#ffffff"))
                        return QBrush(QColor(tool.palette.color(symbol)))
                    if role == foreground_role and symbol:
                        return QBrush(QColor("#111111"))
                    if role == text_alignment_role:
                        return align_center
                    if role == tooltip_role and symbol:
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

            def headerData(self, section, orientation, role=display_role):
                if role != display_role:
                    return None
                if orientation == horizontal:
                    if section < self.META_COLUMNS:
                        return ("Sequence", "Type", "Source")[section]
                    column = section - self.META_COLUMNS
                    return str(column + 1) if column % 10 == 0 else ""
                return str(section + 1)

            def flags(self, index):
                if not index.isValid():
                    return item_is_drop_enabled
                flags = item_is_enabled | item_is_selectable
                if tool._workspace_row_index(index.row()) is not None:
                    # Residue cells must remain available for click-and-drag
                    # range selection.  Rows are draggable only by their
                    # Sequence/Type/Source cells.
                    if index.column() < self.META_COLUMNS:
                        flags |= item_is_drag_enabled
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
                    destination = max(0, view_row - int(tool.show_consensus))
                return tool.move_rows_to(row_ids, destination)

            def reset(self):
                self.beginResetModel()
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
        from Qt.QtWidgets import QStyledItemDelegate

        align_center = _qt_value(Qt, "AlignCenter", "AlignmentFlag.AlignCenter")

        class Delegate(QStyledItemDelegate):
            def paint(self, painter, option, index):
                if index.column() < tool.table_model.META_COLUMNS or (
                    tool.show_consensus and index.row() == 0
                ):
                    return super().paint(painter, option, index)
                row = tool.workspace.rows[index.row() - int(tool.show_consensus)]
                sequence_column = index.column() - tool.table_model.META_COLUMNS
                annotation = row.annotation_at_column(
                    tool.workspace.scheme, sequence_column
                )
                main_option = type(option)(option)
                if tool.show_numbering:
                    main_option.rect.setBottom(
                        option.rect.top() + int(option.rect.height() * 0.62)
                    )
                super().paint(painter, main_option, index)
                if annotation:
                    painter.save()
                    if tool.show_numbering:
                        small = painter.font()
                        small.setPixelSize(
                            max(2, round(tool._scaled_font_pixels() * 0.65))
                        )
                        painter.setFont(small)
                        painter.setPen(QColor("#333333"))
                        label_rect = option.rect.adjusted(
                            0, int(option.rect.height() * 0.55), 0, -1
                        )
                        painter.drawText(label_rect, align_center, annotation.label)
                    if (
                        tool.workspace.color_mode == "residue"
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

    def __init__(self, session, tool_name, *, workspace=None, palette=None):
        super().__init__(session, tool_name)
        self.display_name = "Antibody MSA"
        self.workspace = workspace or AlignmentWorkspace()
        self.palette = palette or self._default_palette()
        self.show_consensus = True
        self.show_numbering = True
        self.column_width = 34
        self.hide_reference_colors = False
        self._numbering_engine = None
        self._numbering_lock = threading.Lock()
        self._alignment_lock = threading.Lock()
        self._async_jobs = set()
        self._updating_selection = False
        self._selection_handler = None
        self._model_handler = None
        self._ui_ready = False

        from chimerax.ui import MainToolWindow

        self.tool_window = MainToolWindow(self, close_destroys=False)
        try:
            self._build_ui()
            self._install_handlers()
            self.tool_window.manage("side")
            self._ui_ready = True
            self.session.logger.info(
                "Antibody MSA UI initialized with %d controls and %d rows"
                % (self._control_count, len(self.workspace.rows))
            )
        except Exception:
            # Avoid leaving another unusable blank ToolInstance in the session.
            try:
                super().delete()
            finally:
                raise

    def _default_palette(self):
        path = Path(__file__).parent / "data" / "default.csmsa"
        return AminoPalette.from_file(path)

    def _build_ui(self):
        from Qt.QtCore import Qt
        from Qt.QtGui import QKeySequence, QShortcut
        from Qt.QtWidgets import (
            QAbstractItemView,
            QCheckBox,
            QComboBox,
            QHBoxLayout,
            QLabel,
            QPushButton,
            QSpinBox,
            QTableView,
            QVBoxLayout,
        )

        # MainToolWindow.ui_area is already the content widget.  Attach the
        # layout directly, as recommended by the ChimeraX tool API; an extra
        # wrapper widget can end up with a zero-sized geometry in some dock
        # configurations.
        outer = QVBoxLayout()
        outer.setContentsMargins(6, 6, 6, 6)
        outer.setSpacing(5)
        self.tool_window.ui_area.setLayout(outer)
        self.tool_window.ui_area.setMinimumSize(640, 260)
        source_controls = QHBoxLayout()
        display_controls = QHBoxLayout()
        reference_controls = QHBoxLayout()
        active_controls = source_controls
        self._control_count = 0

        def button(label, callback, tip=None):
            widget = QPushButton(label)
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
        outer.addWidget(self.empty_banner)

        button("Add Selected", self.add_selected_chains)
        button("Add Open Chains…", self.show_chain_picker)
        button("Import FASTA…", self.import_fasta_dialog)
        button("Export Alignment…", self.export_alignment_dialog)
        button("Remove", self.remove_selected_rows)
        button("↑", lambda: self.move_selected_rows(-1), "Move selected rows up")
        button("↓", lambda: self.move_selected_rows(1), "Move selected rows down")
        button("Realign", self.realign)
        source_controls.addStretch(1)
        outer.addLayout(source_controls)

        active_controls = display_controls
        display_controls.addWidget(QLabel("Scheme:"))
        self.scheme_combo = QComboBox()
        self.scheme_combo.addItems([scheme.upper() for scheme in VALID_SCHEMES])
        self.scheme_combo.setCurrentText(self.workspace.scheme.upper())
        self.scheme_combo.currentTextChanged.connect(
            lambda text: self.set_scheme(text.lower())
        )
        display_controls.addWidget(self.scheme_combo)
        display_controls.addWidget(QLabel("Colors:"))
        self.color_combo = QComboBox()
        self.color_combo.addItems(["Residue Type", "CDR"])
        self.color_combo.setCurrentIndex(1 if self.workspace.color_mode == "cdr" else 0)
        self.color_combo.currentIndexChanged.connect(
            lambda index: self.set_color_mode("cdr" if index else "residue")
        )
        display_controls.addWidget(self.color_combo)
        button("Load Palette…", self.load_palette_dialog)
        button("Apply to Structures", self.apply_colors_to_structures)
        button(
            "Float / Dock",
            self.toggle_floating,
            "Detach or redock this live tool window",
        )
        display_controls.addStretch(1)
        outer.addLayout(display_controls)

        self.consensus_checkbox = QCheckBox("Consensus")
        self.consensus_checkbox.setChecked(self.show_consensus)
        self.consensus_checkbox.toggled.connect(self.set_consensus_visible)
        reference_controls.addWidget(self.consensus_checkbox)
        self.hide_numbers_button = QPushButton("Hide antibody numbers")
        self.hide_numbers_button.setCheckable(True)
        self.hide_numbers_button.toggled.connect(self.set_numbers_hidden)
        reference_controls.addWidget(self.hide_numbers_button)
        reference_controls.addWidget(QLabel("Reference:"))
        self.reference_combo = QComboBox()
        self.reference_combo.currentIndexChanged.connect(lambda _index: self._refresh())
        reference_controls.addWidget(self.reference_combo)
        self.hide_matches_button = QPushButton("Hide matching colors")
        self.hide_matches_button.setCheckable(True)
        self.hide_matches_button.toggled.connect(self.set_hide_reference_colors)
        reference_controls.addWidget(self.hide_matches_button)
        reference_controls.addWidget(QLabel("Cell width:"))
        self.scale_spin = QSpinBox()
        self.scale_spin.setRange(6, 80)
        self.scale_spin.setSuffix(" px")
        self.scale_spin.setValue(self.column_width)
        self.scale_spin.valueChanged.connect(self.set_column_width)
        reference_controls.addWidget(self.scale_spin)
        reference_controls.addStretch(1)
        outer.addLayout(reference_controls)

        self.table = QTableView()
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
        self.table.verticalHeader().setDefaultSectionSize(38)
        self.table.horizontalHeader().setMinimumSectionSize(4)
        self.table.horizontalHeader().setDefaultSectionSize(34)
        self.table.setColumnWidth(0, 180)
        self.table.setColumnWidth(1, 55)
        self.table.setColumnWidth(2, 85)
        self.table.selectionModel().selectionChanged.connect(
            self._table_selection_changed
        )
        self.copy_shortcut = QShortcut(QKeySequence.Copy, self.table)
        self.copy_shortcut.activated.connect(self.copy_selected_sequences)
        outer.addWidget(self.table, 1)

        status_row = QHBoxLayout()
        self.status_label = QLabel("Add chains or import a FASTA file to begin.")
        self.status_label.setWordWrap(True)
        status_row.addWidget(self.status_label, 1)
        outer.addLayout(status_row)
        self._refresh_reference_combo()
        self.set_column_width(self.column_width)

    def _install_handlers(self):
        from chimerax.core.selection import SELECTION_CHANGED

        self._selection_handler = self.session.triggers.add_handler(
            SELECTION_CHANGED, self._structure_selection_changed
        )
        from chimerax.core.models import REMOVE_MODELS

        self._model_handler = self.session.triggers.add_handler(
            REMOVE_MODELS, self._models_removed
        )

    def _status(self, message, *, log=False):
        self.status_label.setText(message)
        self.session.logger.status(message)
        if log:
            self.session.logger.info(message)

    def _selected_cells(self):
        """Return selection in stable row-ID/column coordinates."""
        selected = []
        for index in self.table.selectionModel().selectedIndexes():
            row_index = self._workspace_row_index(index.row())
            if row_index is not None:
                selected.append((self.workspace.rows[row_index].row_id, index.column()))
        return selected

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
                    index.column() - self.table_model.META_COLUMNS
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
                if row is not None and column < self.table_model.columnCount():
                    selection.select(
                        self.table_model.index(row + int(self.show_consensus), column),
                        select_flag,
                    )
        finally:
            self._updating_selection = False

    def _refresh(self, *, preserve_selection=False):
        selected = self._selected_cells() if preserve_selection else []
        self.table_model.reset()
        self._refresh_reference_combo()
        self.empty_banner.setVisible(not self.workspace.rows)
        self.table.setColumnWidth(0, 180)
        self.table.setColumnWidth(1, 55)
        self.table.setColumnWidth(2, 85)
        self._restore_selected_cells(selected)

    def toggle_floating(self):
        self.tool_window.floating = not self.tool_window.floating

    def set_consensus_visible(self, visible):
        self.show_consensus = bool(visible)
        self._refresh()

    def set_numbers_hidden(self, hidden):
        self.show_numbering = not bool(hidden)
        self._update_row_height()
        self._refresh()

    def _update_row_height(self):
        font_pixels = self._scaled_font_pixels()
        if self.show_numbering:
            height = max(9, round(self.column_width * 1.15))
        else:
            height = max(6, self.column_width)
        self.table.verticalHeader().setDefaultSectionSize(height)

    def _scaled_font_pixels(self):
        return max(3, round(self.column_width * 0.5))

    def set_column_width(self, pixels):
        self.column_width = int(pixels)
        header = self.table.horizontalHeader()
        header.setDefaultSectionSize(self.column_width)
        font = self.table.font()
        font.setPixelSize(self._scaled_font_pixels())
        self.table.setFont(font)
        self._update_row_height()
        self._refresh()
        for column in range(self.table_model.META_COLUMNS, self.table_model.columnCount()):
            self.table.setColumnWidth(column, self.column_width)

    def set_hide_reference_colors(self, hide):
        self.hide_reference_colors = bool(hide)
        self._refresh()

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
        row = view_row - int(self.show_consensus)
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
        self._refresh()

    def load_palette(self, path):
        self.palette = AminoPalette.from_file(path)
        self._refresh()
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

    def realign(self):
        if len(self.workspace.rows) < 2:
            self._status("At least two sequences are required for multiple alignment.")
            return
        generation = self.workspace.generation
        rows = list(self.workspace.rows)
        scheme = self.workspace.scheme
        has_numbering = any(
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
            lambda result, error: self._alignment_finished(generation, result, error),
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
        self._refresh()
        self._status("Locally aligned %d sequences." % len(self.workspace.rows))

    def number_rows(self):
        if not self.workspace.rows:
            return
        named = {str(row.row_id): row.sequence for row in self.workspace.rows}
        generation = self.workspace.generation
        self._status("Applying antibody numbering…")

        def operation():
            if self._numbering_engine is None:
                from .numbering import NumberingEngine

                self._numbering_engine = NumberingEngine()
            with self._numbering_lock:
                return self._numbering_engine.number(named)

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
            if len(self.workspace.rows) > 1:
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
        if len(self.workspace.rows) > 1:
            self.realign()

    def _run_async(self, operation, callback):
        job = _AsyncCall(self.tool_window.ui_area, operation, callback)
        self._async_jobs.add(job)

        def cleanup(*_):
            self._async_jobs.discard(job)

        job.signals.finished.connect(cleanup)

    def _table_selection_changed(self, *_):
        if self._updating_selection:
            return
        residues = []
        for index in self.table.selectionModel().selectedIndexes():
            if index.column() < self.table_model.META_COLUMNS:
                continue
            workspace_row = self._workspace_row_index(index.row())
            if workspace_row is None:
                continue
            row = self.workspace.rows[workspace_row]
            residue = row.residue_at_column(
                index.column() - self.table_model.META_COLUMNS
            )
            if residue is not None and not getattr(residue, "deleted", False):
                residues.append(residue)
        self._updating_selection = True
        try:
            self.session.selection.clear()
            for residue in residues:
                residue.atoms.selected = True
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
                            index = self.table_model.index(
                                row_index + int(self.show_consensus),
                                self.table_model.META_COLUMNS + column,
                            )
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
                if self.workspace.color_mode == "cdr":
                    values = row.annotations.get(self.workspace.scheme, ())
                    annotation = (
                        values[sequence_index] if sequence_index < len(values) else None
                    )
                    if not annotation or annotation.region not in CDR_COLORS:
                        continue
                    hex_color = CDR_COLORS[annotation.region]
                elif sequence_index < len(row.sequence):
                    if self.hide_reference_colors:
                        reference = self.reference_row()
                        column = row.sequence_index_to_column(sequence_index)
                        if (
                            reference is not None
                            and column is not None
                            and column < len(reference.aligned)
                            and reference.aligned[column] == row.sequence[sequence_index]
                        ):
                            continue
                    hex_color = self.palette.color(row.sequence[sequence_index])
                else:
                    continue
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

    def take_snapshot(self, session, flags):
        return {
            "version": 1,
            "workspace": self.workspace.snapshot(),
            "palette": self.palette.to_text(),
            "palette_name": self.palette.name,
            "show_consensus": self.show_consensus,
            "show_numbering": self.show_numbering,
            "column_width": self.column_width,
            "hide_reference_colors": self.hide_reference_colors,
            "reference_row_id": self.reference_combo.currentData(),
        }

    @classmethod
    def restore_snapshot(cls, session, data):
        workspace = AlignmentWorkspace.restore(data.get("workspace", {}))
        from .numbering import refresh_workspace_regions

        refresh_workspace_regions(workspace)
        palette = AminoPalette.parse(
            data.get("palette", "AMINO\n*=#ffffff\n"),
            name=data.get("palette_name", "Restored"),
        )
        tool = cls(session, "Antibody MSA", workspace=workspace, palette=palette)
        tool.consensus_checkbox.setChecked(data.get("show_consensus", True))
        tool.hide_numbers_button.setChecked(not data.get("show_numbering", True))
        tool.scale_spin.setValue(data.get("column_width", 34))
        tool.hide_matches_button.setChecked(data.get("hide_reference_colors", False))
        reference_index = tool.reference_combo.findData(data.get("reference_row_id"))
        if reference_index >= 0:
            tool.reference_combo.setCurrentIndex(reference_index)
        cls._instance_by_session[session] = tool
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
        self._refresh()
        if len(self.workspace.rows) > 1:
            self.realign()

    def delete(self):
        for handler in (self._selection_handler, self._model_handler):
            if handler is not None:
                try:
                    handler.remove()
                except Exception:
                    pass
        self._instance_by_session.pop(self.session, None)
        super().delete()
