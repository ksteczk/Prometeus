# -*- mode: python ; coding: utf-8 -*-

from pathlib import Path
from PyInstaller.utils.hooks import collect_all, collect_dynamic_libs, collect_submodules

ROOT = Path(SPECPATH).resolve().parent
SRC = ROOT / "src"

docx_datas, docx_bins, docx_hidden = collect_all("docx")

hiddenimports = []
hiddenimports += collect_submodules("glcontext")
hiddenimports += collect_submodules("moderngl")
hiddenimports += collect_submodules("numpy.core")
hiddenimports += collect_submodules("numpy._core")
hiddenimports += ["gemmi", "gemmi.gemmi_ext", "tmtools", "tmtools._bindings", "tmtools.helpers", "tmtools.io"]
hiddenimports += docx_hidden

binaries = []
binaries += collect_dynamic_libs("tmtools")
binaries += collect_dynamic_libs("gemmi")
binaries += docx_bins

datas = []
datas += docx_datas
datas += [(str(SRC / "prometeus" / "assets" / "splashscreen.jpg"), "prometeus/assets")]

excludes = [
    "PySide6.QtWebEngine",
    "PySide6.QtWebEngineCore",
    "PySide6.QtWebEngineWidgets",
    "PySide6.QtWebChannel",
    "PySide6.QtPdf",
    "PySide6.QtPdfWidgets",
    "PySide6.Qt3DCore",
    "PySide6.Qt3DRender",
    "PySide6.QtMultimedia",
    "PySide6.QtMultimediaWidgets",
    "PySide6.QtQuick",
    "PySide6.QtQml",
    "tkinter",
]

a = Analysis(
    [str(SRC / "prometeus" / "__main__.py")],
    pathex=[str(SRC)],
    binaries=binaries,
    datas=datas,
    hiddenimports=hiddenimports,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=excludes,
    noarchive=False,
)

pyz = PYZ(a.pure)

exe = EXE(
    pyz,
    a.scripts,
    a.binaries,
    a.datas,
    [],
    name="Prometeus",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,
    console=False,
    disable_windowed_traceback=False,
    argv_emulation=False,
)
