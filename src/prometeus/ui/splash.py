"""Startup splash screen and clean artwork helpers for Prometeus."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QRectF, Qt
from PySide6.QtGui import QColor, QFont, QLinearGradient, QPainter, QPixmap
from PySide6.QtWidgets import QApplication, QSplashScreen

from prometeus import __version__


def splash_image_path() -> Path:
    """Return the path to the bundled splashscreen image."""
    return Path(__file__).resolve().parent.parent / "assets" / "splashscreen.jpg"


def load_clean_splash_pixmap(
    *,
    target_width: int | None = None,
    include_footer_strip: bool = True,
) -> QPixmap:
    """Load splashscreen artwork with the baked-in placeholder footer masked or cropped."""
    path = splash_image_path()
    if not path.is_file():
        return QPixmap()
    pix = QPixmap(str(path))
    if pix.isNull():
        return QPixmap()

    w, h = pix.width(), pix.height()
    if not include_footer_strip:
        out = pix.copy(0, 0, w, max(1, int(h * 0.928)))
    else:
        out = pix.copy()
        sample_y = max(0, min(h - 1, int(h * 0.920)))
        mask_y = max(0, min(h - 1, int(h * 0.930)))
        img = out.toImage()
        left_c = img.pixelColor(max(0, int(w * 0.05)), sample_y)
        mid_c = img.pixelColor(w // 2, sample_y)
        right_c = img.pixelColor(min(w - 1, int(w * 0.95)), sample_y)

        grad = QLinearGradient(0, mask_y, w, mask_y)
        grad.setColorAt(0.0, left_c)
        grad.setColorAt(0.5, mid_c)
        grad.setColorAt(1.0, right_c)

        painter = QPainter(out)
        painter.fillRect(0, mask_y, w, h - mask_y, grad)
        painter.end()

    if target_width is not None and target_width > 0 and out.width() != target_width:
        out = out.scaledToWidth(target_width, Qt.SmoothTransformation)
    return out


class PrometeusSplashScreen(QSplashScreen):
    """Frameless startup splash screen showing version and initialization progress."""

    def __init__(self, target_width: int = 820) -> None:
        pix = load_clean_splash_pixmap(target_width=target_width, include_footer_strip=True)
        if pix.isNull():
            pix = QPixmap(target_width, int(target_width * 9 / 16))
            pix.fill(QColor(15, 20, 28))
        super().__init__(
            pix,
            Qt.SplashScreen | Qt.FramelessWindowHint | Qt.WindowStaysOnTopHint,
        )
        self._progress: float = 0.0
        self._status_message: str = "Starting Prometeus..."

    def set_progress(self, progress: float, message: str) -> None:
        self._progress = max(0.0, min(1.0, float(progress)))
        self._status_message = message
        self.repaint()
        app = QApplication.instance()
        if app is not None:
            app.processEvents()

    def drawContents(self, painter: QPainter) -> None:
        w = self.width()
        h = self.height()
        if w <= 0 or h <= 0:
            return

        painter.save()
        painter.setRenderHint(QPainter.Antialiasing, True)

        margin_x = int(w * 0.055)
        bar_w = max(40, w - 2 * margin_x)
        text_y = int(h * 0.942)
        text_h = max(14, h - text_y - 9)

        font = QFont(self.font())
        font.setPointSize(9)
        painter.setFont(font)
        painter.setPen(QColor("#b8c4d0"))
        painter.drawText(
            QRectF(margin_x, text_y, bar_w, text_h),
            Qt.AlignLeft | Qt.AlignVCenter,
            f"Version {__version__}  |  {self._status_message}",
        )

        bar_h = 3.0
        bar_y = float(h - 7)
        painter.setPen(Qt.NoPen)
        painter.setBrush(QColor("#262d38"))
        painter.drawRoundedRect(QRectF(margin_x, bar_y, bar_w, bar_h), 1.5, 1.5)

        if self._progress > 0.0:
            fill_w = max(4.0, bar_w * self._progress)
            grad = QLinearGradient(margin_x, bar_y, margin_x + bar_w, bar_y)
            grad.setColorAt(0.0, QColor("#d97706"))
            grad.setColorAt(0.65, QColor("#f59e0b"))
            grad.setColorAt(1.0, QColor("#fcd34d"))
            painter.setBrush(grad)
            painter.drawRoundedRect(QRectF(margin_x, bar_y, fill_w, bar_h), 1.5, 1.5)

        painter.restore()
