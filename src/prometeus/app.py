"""Application entry point configuring OpenGL 3.3 Core surface format and Qt windows."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

from PySide6.QtGui import QSurfaceFormat
from PySide6.QtWidgets import QApplication

from prometeus import __version__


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

    from prometeus.ui.main_window import MainWindow

    win = MainWindow()
    win.show()
    win.show_satellite_windows()

    if args.files:
        win.load_paths([Path(f) for f in args.files])

    if args.smoke_test:
        app.processEvents()
        try:
            import math
            import gemmi
            import numpy as np
            import tmtools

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

    return app.exec()
