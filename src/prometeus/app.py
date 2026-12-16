"""Application entry point configuring OpenGL 3.3 Core surface format and Qt windows."""

from __future__ import annotations

import argparse
from datetime import datetime
from pathlib import Path
import sys
import time
import traceback

from PySide6.QtCore import QTimer
from PySide6.QtGui import QSurfaceFormat
from PySide6.QtWidgets import QApplication

from prometeus import __version__


def _install_crash_logger() -> None:
    """Append unhandled Python tracebacks to ~/.prometeus/crash.log for diagnostics."""
    orig_hook = sys.excepthook

    def _hook(exc_type, exc_value, exc_tb):
        try:
            log_path = Path.home() / ".prometeus" / "crash.log"
            log_path.parent.mkdir(parents=True, exist_ok=True)
            stamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
            body = "".join(traceback.format_exception(exc_type, exc_value, exc_tb))
            with log_path.open("a", encoding="utf-8") as f:
                f.write(f"--- {stamp} (Prometeus {__version__}) ---\n{body}\n")
        except Exception:
            pass
        orig_hook(exc_type, exc_value, exc_tb)

    sys.excepthook = _hook


def _configure_opengl_format() -> None:
    fmt = QSurfaceFormat()
    fmt.setRenderableType(QSurfaceFormat.OpenGL)
    fmt.setProfile(QSurfaceFormat.CoreProfile)
    fmt.setVersion(3, 3)
    fmt.setDepthBufferSize(24)
    fmt.setSamples(4)
    QSurfaceFormat.setDefaultFormat(fmt)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="prometeus", description="Prometeus 3D Protein Alignment Viewer")
    parser.add_argument("--version", action="store_true", help="Print version and exit")
    parser.add_argument("--smoke-test", action="store_true", help="Initialize GUI/OpenGL briefly and exit 0")
    parser.add_argument("files", nargs="*", help="PDB, mmCIF, or .prometeus files to open")
    args = parser.parse_args(argv)

    if args.version:
        print(f"Prometeus {__version__}")
        return 0

    _configure_opengl_format()
    app = QApplication(sys.argv)
    app.setApplicationName("Prometeus")
    app.setApplicationVersion(__version__)

    from prometeus.ui.splash import PrometeusSplashScreen, load_clean_splash_pixmap, splash_image_path

    if args.smoke_test:
        from prometeus.ui.main_window import MainWindow

        win = MainWindow()
        win.show()
        win.show_satellite_windows()

        if args.files:
            win.load_paths([Path(f) for f in args.files])

        app.processEvents()
        try:
            import math
            import docx
            import gemmi
            import numpy as np
            import tmtools

            assert splash_image_path().is_file()
            assert not load_clean_splash_pixmap().isNull()
            _sp = PrometeusSplashScreen()
            _sp.set_progress(1.0, "Smoke test")
            _sp.close()

            _doc = docx.Document()
            assert _doc is not None

            if win.canvas.ctx is not None:
                assert win.canvas.prog is not None
                assert win.canvas._lasso_prog is not None

            pdb_sample = (
                "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C\n"
                "END\n"
            )
            st = gemmi.read_pdb_string(pdb_sample)
            assert len(st) == 1

            t = np.linspace(0.0, 2.0 * math.pi, 12)
            c1 = np.column_stack([2.3 * np.cos(t), 2.3 * np.sin(t), 1.5 * t])
            c2 = c1 + np.array([5.0, -3.0, 2.0])
            res = tmtools.tm_align(c1, c2, "A" * 12, "A" * 12)
            assert res.rmsd < 1e-3
        except Exception:
            win.close()
            app.processEvents()
            return 2

        win.close()
        app.processEvents()
        return 0

    t0 = time.monotonic()
    _install_crash_logger()
    splash = PrometeusSplashScreen()
    splash.show()
    splash.set_progress(0.15, "Loading OpenGL context & shaders...")

    from prometeus.ui.main_window import MainWindow

    splash.set_progress(0.50, "Initializing 3D viewer & alignment engine...")
    win = MainWindow()
    win._startup_splash = splash  # keep alive until finish timer fires

    splash.set_progress(0.80, "Preparing workspace windows...")
    if args.files:
        splash.set_progress(0.92, "Loading input files...")
        win.load_paths([Path(f) for f in args.files])

    win.show()
    win.show_satellite_windows()
    splash.set_progress(1.0, "Ready.")

    remaining_ms = max(0, int((1.2 - (time.monotonic() - t0)) * 1000))
    if remaining_ms > 0:
        QTimer.singleShot(remaining_ms, lambda: splash.finish(win))
    else:
        splash.finish(win)

    return app.exec()
