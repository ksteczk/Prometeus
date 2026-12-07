# Prometeus

Cross-platform (Linux & Windows) **3D protein structure viewer, superposition tool, and Insight II–style manual structural sequence aligner**, built for inspecting and aligning strongly divergent protein families.

Prometeus combines:
- **Insight II–inspired 3D canvas & Sequence Alignment window**: black background, crisp bonded line rendering with bond orders (`1`/`2`/`3`/aromatic), linear *depth cue* + *slab* clipping, depth-cue-aware lasso selection, and bidirectional 3D ↔ sequence coloring.
- **Interactive mouse-driven sequence alignment**: drag residues and gap blocks smoothly with LMB / MMB / RMB (including across wrapped lines) to align structurally equivalent columns manually.
- **SPDBV-style Control Panel**: per-structure and per-residue toggles (`Cα`, `BB`, `SC`, color swatch) with a dedicated **Ligands / HETATM** section.
- **One-hand keyboard + mouse workflow**: left hand switches modes (`c`, `d`, `h`, `s`, `a`, `1–9`, `0`, `Enter`, `Esc`, `Ctrl+Z`/`Ctrl+Y`) while right hand stays on the mouse.

---

## Features

- **3D Rendering (OpenGL 3.3 Core / ModernGL)**:
  - Line-only representation (no atom spheres) with covalent bond orders (single, double, triple, aromatic) and half-bond coloring on Cα traces.
  - Default element colors: `C` white, `O` red, `N` blue, `S` yellow, `H` teal (`P` orange, others distinct).
  - Independent per-residue `Cα trace`, `Backbone`, `Sidechain`, and `Ligand` visibility.
  - Real-time linear *depth cue* + *slab* clipping; lasso selection automatically ignores atoms dimmed below the visibility threshold or clipped outside the slab.
- **Structure Superposition**:
  - **Manual (Kabsch SVD)**: click alternating atom pairs on two structures (`s` mode) and press `Enter` (first atom of the first pair sets mobile → target direction).
  - **Automatic (`TM-align`)**: via native `tmtools` C++ bindings (`s` → `a` + click mobile structure). Optionally transfers the TM-align sequence correspondence into the Sequence Window while preserving existing manual alignments among other structures.
  - Optional auto-superposition onto the active reference structure upon loading new structures (`Settings -> Preferences...`).
- **Input / Output**:
  - Open `.pdb`, `.ent`, `.cif`, `.mmcif` (and `.gz` compressed variants) via `File -> Open` or Drag & Drop.
  - Multi-chain dialog: load chains as separate sequence rows or combine selected chains sequentially into one structure; toggle ligands and waters.
  - Save/load full sessions as self-contained `.prometeus` archives (ZIP containing raw structure files + JSON state for transforms, alignment gaps, colors, display flags, camera/pivot/slab, and preferences).
  - **Export Sequence Alignment (FASTA)** and **Export Superposed Structures (PDB)** (exports every structure in its current superposed coordinates for PyMOL / ChimeraX).

---

## Download Prebuilt Binaries (GitHub Releases)

Prebuilt standalone executables for **Windows (`Prometeus.exe`)** and **Linux (`Prometeus-linux-x86_64.tar.gz`)** are built automatically by GitHub Actions (`.github/workflows/release.yml`) and published on the [Releases](https://github.com/ksteczk/Prometeus/releases) page whenever a version tag (`v*`) is pushed:

- **Windows**: Download `Prometeus.exe` and double-click (no Python installation required).
- **Linux**: Download `Prometeus-linux-x86_64.tar.gz`, extract, and run `./Prometeus`:
  ```bash
  tar -xzf Prometeus-linux-x86_64.tar.gz
  ./Prometeus
  ```

---

## Installation & Running from Source

### Requirements
- **Python 3.11 or 3.12** (64-bit)
- **OpenGL 3.3+ capable GPU/driver**
- Dependencies (installed automatically via `pyproject.toml`):
  `PySide6 >= 6.7`, `moderngl >= 5.10`, `numpy >= 1.26`, `gemmi >= 0.6.5`, `tmtools >= 0.1.0`

### Linux
```bash
git clone git@github.com:ksteczk/Prometeus.git
cd Prometeus

python3 -m venv .venv-linux   # or: virtualenv -p python3 .venv-linux
.venv-linux/bin/pip install --upgrade pip
.venv-linux/bin/pip install -e ".[linux-dev]"

./run_linux.sh
# Or pass structure / project files directly:
./run_linux.sh protein1.pdb protein2.cif
```

### Windows (from source)
```powershell
git clone https://github.com/ksteczk/Prometeus.git
cd Prometeus

py -3.12 -m venv .venv-win
.\.venv-win\Scripts\pip.exe install --upgrade pip
.\.venv-win\Scripts\pip.exe install -e ".[dev]"

.\.venv-win\Scripts\python.exe -m prometeus
```

> **Note:** Do not share a single `venv` directory between Linux and Windows on a network mount—keep `.venv-linux` and `.venv-win` separate.

---

## Building Standalone Windows `.exe`

A PyInstaller specification (`packaging/prometeus.spec`) and helper build script (`packaging/build_win.ps1`) are included.

1. Ensure the Windows 3.12 virtualenv at `C:\tmp\Prometeus\.venv-win` (or update `$PyInstaller` in `packaging/build_win.ps1`) has `.[dev]` installed (`pyinstaller >= 6.0`).
2. Run:
   ```powershell
   powershell -ExecutionPolicy Bypass -File packaging\build_win.ps1
   ```
3. The script stages build artifacts on fast local storage (`C:\tmp\Prometeus\build`, `C:\tmp\Prometeus\dist_stage`) and copies the resulting single-file binary to:
   - `C:\tmp\Prometeus\dist\Prometeus.exe`
   - `dist-win\Prometeus.exe`

### Packaging Notes (`prometeus.spec`)
- Bundles `glcontext` and `moderngl` submodules for dynamic OpenGL WGL initialization.
- Explicitly collects `numpy.core` and `numpy._core` submodules (required on NumPy 2.x because the `tmtools` C++ extension dynamically imports `numpy.core.multiarray`).
- Excludes unused heavy Qt modules (`QtWebEngine`, `QtPdf`, `Qt3D`, `QtMultimedia`, `QtQuick`, `QtQml`) to keep the executable compact.

### CLI Flags
```bash
prometeus --version      # Print version and exit
prometeus --smoke-test   # Verify GUI/OpenGL, gemmi, and tmtools.tm_align initialization
prometeus a.pdb b.cif    # Open structures on startup
```

---

## Running Tests

Tests run headless (`QT_QPA_PLATFORM=offscreen` on Linux) and cover structure I/O, bond orders, PDB export, all Insight II alignment operations, Kabsch & TM-align superposition, depth-cue lasso math, `.prometeus` project round-trip, Undo/Redo, and UI smoke checks.

```bash
# Linux
QT_QPA_PLATFORM=offscreen .venv-linux/bin/pytest tests -v
```

```powershell
# Windows
C:\tmp\Prometeus\.venv-win\Scripts\pytest.exe tests -v
```

---

## Mouse & Keyboard Controls (One-Hand Workflow)

### 3D Canvas
| Action | Control |
| --- | --- |
| Rotate around pivot | **RMB + drag** |
| Set rotation pivot to atom | **MMB click** on atom |
| Pan camera | **MMB + drag** |
| Adjust depth cue / slab thickness | **Mouse wheel** |
| Zoom | **Shift + wheel** or **MMB + RMB + drag** |
| Lasso residue selection (Navigate mode) | **LMB + drag** (**Shift** adds to selection; ignores atoms below depth-cue threshold or outside slab) |
| Pick single residue (Navigate mode) | **LMB click** |

### One-Hand Keyboard Modes (Active Across All Windows)
| Key | Mode / Action |
| --- | --- |
| **`c`** | **Color mode**: opens a 5×5 color palette under the cursor (`Shift+click` a color to immediately paint lasso-selected residues). Click any atom in 3D or residue in the Sequence window to color it. |
| **`1` – `9`** *(in `c` mode)* | Select predefined quick colors `1`–`9` (also shown as toolbar buttons). |
| **`0`** *(in `c` mode)* | Reset active brush to **By Element** (`C`=white, `O`=red, `N`=blue, `S`=yellow, `H`=teal). |
| **`d`** | **Display mode**: opens quick list (`Sidechain`, `Backbone`, `Full`, `C-alpha trace`, `Ligand`) under the cursor. Click atoms in 3D to show (`Shift+click` in popup applies to lasso selection). |
| **`h`** | **Hide mode**: same quick list under the cursor; click atoms in 3D to hide (`Shift+click` in popup applies to lasso selection). |
| **`s`** | **Superpose mode**: click structure 1 (temporary **green**) and structure 2 (temporary **orange**) in either the 3D canvas or Sequence window. |
| **`a`** *(in `s` mode)* | Arm automatic **TM-align**: click either the green or orange structure (3D or Sequence) to align it onto the other. A banner offers one-click transfer of the TM-align sequence correspondence without disturbing other aligned sequences. |
| **`Enter`** *(in `s` mode)* | Apply manual **Kabsch SVD** superposition after picking ≥ 3 alternating atom pairs in 3D (the first atom of the first pair defines mobile → target direction). |
| **`Esc`** | Exit current mode and return to **Navigate** mode. |
| **`Ctrl+S` / `Ctrl+Shift+S`** | Save project (`.prometeus`) / Save Project As (works across all windows; automatic backup every 5 min). |
| **`Ctrl+Z` / `Ctrl+Y`** | Undo / Redo (colors, display toggles, alignment drags, superpositions, structure add/remove). |

### Sequence Alignment Window (Insight II Style)
| Action | Control |
| --- | --- |
| Set active reference structure | **Click** any sequence row (marked `*`; used by `auto_superpose_on_load` and `s` mode) |
| Shift residue & suffix right (create/widen gap) | **RMB + drag right** on a residue |
| Pull suffix left into gap immediately to its left | **RMB + drag left** on a residue |
| Shift prefix left (keeping suffix aligned) | **LMB + drag left** on a residue |
| Pull prefix right into gap immediately to its right | **LMB + drag right** on a residue |
| Shift entire sequence row left/right | **MMB + drag** on a residue |
| Slide an entire gap block (`-`) left/right | **MMB + drag** on a gap character |
| Reorder sequences | **LMB + drag** sequence name in left gutter |
| Paint residues *(in `c` mode)* | **LMB click / drag** on sequence letters |

> Dragging works continuously across wrapped blocks when **Wrap lines** is enabled. You can also adjust font size and toggle **Colored Letters** vs **Colored Blocks**.

### Control Panel
- **Structures table**: toggle global visibility (`Vis`), bulk `Cα` / `BB` / `SC` / `Lig`, click a row to inspect its residues, or remove (`×`).
- **Residues table**: click `Cα` / `BB` / `SC` column headers to toggle the entire structure, click-and-drag vertically down a column to paint toggles, or click `Col` to pick an arbitrary color.
- **Ligands / HETATM table**: independently toggle ligand/ion visibility and colors.

---

## Project Structure

```text
src/prometeus/
├── app.py                   # Entry point, OpenGL 3.3 Core format, CLI flags
├── core/                    # UI-independent data model, alignment, superposition, I/O
│   ├── constants.py
│   ├── bond_topology.py
│   ├── structure.py
│   ├── alignment.py
│   ├── superposition.py
│   ├── commands.py
│   ├── project.py
│   └── io/
│       ├── structure_io.py  # PDB/mmCIF inspection & loading + superposed PDB export
│       └── project_io.py    # .prometeus ZIP+JSON save/load
├── render/                  # ModernGL 3D engine & depth-cue math
│   ├── camera.py
│   ├── geometry.py
│   └── gl_canvas.py
└── ui/                      # PySide6 windows, popups, dialogs
    ├── main_window.py
    ├── sequence_win.py
    ├── control_panel.py
    ├── popups.py
    └── dialogs.py
packaging/
├── prometus.spec
└── build_win.ps1
tests/
```

---

## Author & Citation

Created by **Kamil Steczkiewicz** at the **Institute of Biochemistry and Biophysics, Polish Academy of Sciences**.

If you use Prometeus in your research, please cite this repository (see [CITATION.cff](CITATION.cff) or the **Cite this repository** button on GitHub). To obtain a citable **DOI**, link this GitHub repository to [Zenodo](https://zenodo.org) (`Settings -> GitHub` in Zenodo) — every GitHub Release (`v*`) will then automatically receive a permanent Zenodo DOI.
