"""Cursor-anchored floating popups for 'c' (5x5 colors), 'd' (Display), and 'h' (Hide)."""

from __future__ import annotations

from PySide6.QtCore import QPoint, Qt, Signal
from PySide6.QtGui import QCursor, QGuiApplication, QKeyEvent
from PySide6.QtWidgets import (
    QFrame,
    QGridLayout,
    QLabel,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from prometeus.core.constants import PALETTE_5X5, QUICK_COLORS_1_TO_9, RGB


def _move_near_cursor_clamped(widget: QWidget) -> None:
    widget.adjustSize()
    pos = QCursor.pos()
    screen = QGuiApplication.screenAt(pos) or QGuiApplication.primaryScreen()
    if screen is not None:
        geom = screen.availableGeometry()
        x = min(max(pos.x() + 8, geom.left()), geom.right() - widget.width())
        y = min(max(pos.y() + 8, geom.top()), geom.bottom() - widget.height())
        widget.move(QPoint(x, y))
    else:
        widget.move(pos + QPoint(8, 8))


class ColorMatrixPopup(QWidget):
    """5x5 color matrix popup triggered by 'c' near the mouse cursor."""

    colorSelected = Signal(object, bool)  # (RGB | None, apply_to_selection)
    cancelled = Signal()
    closed = Signal()

    def __init__(self, selection_count: int = 0, parent=None) -> None:
        super().__init__(parent, Qt.Popup | Qt.FramelessWindowHint)
        self.setAttribute(Qt.WA_DeleteOnClose, True)

        outer = QVBoxLayout(self)
        outer.setContentsMargins(6, 6, 6, 6)
        outer.setSpacing(4)

        frame = QFrame(self)
        frame.setStyleSheet(
            "QFrame { background-color: #1c2026; border: 1px solid #485260; border-radius: 6px; }"
        )
        outer.addWidget(frame)

        layout = QVBoxLayout(frame)
        layout.setContentsMargins(8, 8, 8, 8)
        layout.setSpacing(6)

        title = QLabel("Color Mode [c] — Pick Color (1-9 / 0)", frame)
        title.setStyleSheet("color: #dce3ec; font-size: 11px; font-weight: bold; border: none;")
        layout.addWidget(title)

        grid = QGridLayout()
        grid.setSpacing(4)
        layout.addLayout(grid)

        for idx, col in enumerate(PALETTE_5X5):
            r, c = divmod(idx, 5)
            btn = QPushButton(frame)
            btn.setFixedSize(28, 28)
            if col is None:
                btn.setText("0")
                btn.setToolTip("Reset to element colors [0]")
                btn.setStyleSheet(
                    "QPushButton { background-color: #2b313a; color: #f0f4f8; border: 1px solid #7a869a; "
                    "font-weight: bold; border-radius: 3px; }"
                    "QPushButton:hover { border: 2px solid #ffffff; }"
                )
            else:
                shortcut = str(idx + 1) if idx < 9 else ""
                btn.setText(shortcut)
                lum = 0.299 * col[0] + 0.587 * col[1] + 0.114 * col[2]
                fg = "#111111" if lum > 145 else "#ffffff"
                btn.setToolTip(f"RGB{col}" + (f" [Key {shortcut}]" if shortcut else ""))
                btn.setStyleSheet(
                    f"QPushButton {{ background-color: rgb({col[0]}, {col[1]}, {col[2]}); color: {fg}; "
                    f"border: 1px solid #30363d; font-weight: bold; border-radius: 3px; }}"
                    "QPushButton:hover { border: 2px solid #ffffff; }"
                )
            btn.clicked.connect(lambda _checked=False, chosen=col: self._pick(chosen, False))
            grid.addWidget(btn, r, c)

        if selection_count > 0:
            hint = QLabel(f"Tip: Shift-click a color to paint {selection_count} selected", frame)
            hint.setStyleSheet("color: #8be9fd; font-size: 10px; border: none;")
            layout.addWidget(hint)

        # Allow Shift+click to immediately apply to lasso selection
        self._selection_count = selection_count

    def _pick(self, col: RGB | None, apply_sel: bool) -> None:
        from PySide6.QtWidgets import QApplication

        if self._selection_count > 0 and (QApplication.keyboardModifiers() & Qt.ShiftModifier):
            apply_sel = True
        self.colorSelected.emit(col, apply_sel)
        self.close()

    def popup_at_cursor(self) -> None:
        _move_near_cursor_clamped(self)
        self.show()

    def keyPressEvent(self, event: QKeyEvent) -> None:
        if event.isAutoRepeat():
            event.accept()
            return
        key = event.key()
        if key == Qt.Key_Escape:
            self.cancelled.emit()
            self.close()
            event.accept()
            return
        if Qt.Key_1 <= key <= Qt.Key_9:
            self._pick(QUICK_COLORS_1_TO_9[key - Qt.Key_1], False)
            event.accept()
            return
        if key == Qt.Key_0:
            self._pick(None, False)
            event.accept()
            return
        super().keyPressEvent(event)

    def closeEvent(self, event) -> None:
        self.closed.emit()
        super().closeEvent(event)


class DisplayModePopup(QWidget):
    """Floating aspect list popup triggered by 'd' (Display) or 'h' (Hide)."""

    aspectSelected = Signal(str, bool)  # (aspect_name, apply_to_selection)
    cancelled = Signal()
    closed = Signal()

    _OPTIONS: tuple[tuple[str, str], ...] = (
        ("sidechain", "Sidechain"),
        ("backbone", "Backbone"),
        ("full", "Full (Backbone + Sidechain)"),
        ("ca", "C-alpha trace"),
        ("ligand", "Ligand"),
    )

    def __init__(self, is_hide: bool, selection_count: int = 0, parent=None) -> None:
        super().__init__(parent, Qt.Popup | Qt.FramelessWindowHint)
        self.setAttribute(Qt.WA_DeleteOnClose, True)
        self._selection_count = selection_count

        outer = QVBoxLayout(self)
        outer.setContentsMargins(4, 4, 4, 4)

        frame = QFrame(self)
        frame.setStyleSheet(
            "QFrame { background-color: #1c2026; border: 1px solid #485260; border-radius: 6px; }"
        )
        outer.addWidget(frame)

        layout = QVBoxLayout(frame)
        layout.setContentsMargins(8, 8, 8, 8)
        layout.setSpacing(4)

        action = "Hide [h]" if is_hide else "Display [d]"
        title = QLabel(action, frame)
        title.setStyleSheet("color: #dce3ec; font-size: 11px; font-weight: bold; border: none;")
        layout.addWidget(title)

        for key, label in self._OPTIONS:
            btn = QPushButton(label, frame)
            btn.setMinimumWidth(190)
            btn.setStyleSheet(
                "QPushButton { background-color: #262c35; color: #e6edf3; border: 1px solid #39424e; "
                "padding: 5px 10px; text-align: left; border-radius: 4px; }"
                "QPushButton:hover { background-color: #344154; border-color: #58a6ff; }"
            )
            btn.clicked.connect(lambda _checked=False, asp=key: self._pick(asp))
            layout.addWidget(btn)

        if selection_count > 0:
            hint = QLabel(f"Shift-click to apply to {selection_count} selected", frame)
            hint.setStyleSheet("color: #8be9fd; font-size: 10px; border: none;")
            layout.addWidget(hint)

    def _pick(self, aspect: str) -> None:
        from PySide6.QtWidgets import QApplication

        apply_sel = self._selection_count > 0 and bool(QApplication.keyboardModifiers() & Qt.ShiftModifier)
        self.aspectSelected.emit(aspect, apply_sel)
        self.close()

    def popup_at_cursor(self) -> None:
        _move_near_cursor_clamped(self)
        self.show()

    def keyPressEvent(self, event: QKeyEvent) -> None:
        if event.isAutoRepeat():
            event.accept()
            return
        if event.key() == Qt.Key_Escape:
            self.cancelled.emit()
            self.close()
            event.accept()
            return
        super().keyPressEvent(event)

    def closeEvent(self, event) -> None:
        self.closed.emit()
        super().closeEvent(event)
