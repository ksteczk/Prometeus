# GEMINI.md — Kontekst projektu Prometeus i instrukcje dla kolejnych sesji

> [!IMPORTANT]
> **Obowiązkowa zasada dla wszystkich rozmów / agentów pracujących w katalogu `Prometeus`:**
> 1. Na początku sesji przeczytaj ten plik, aby znać aktualną architekturę, konwencje środowiskowe i stan prac.
> 2. Po zakończeniu każdego zadania (kod, poprawki, testy, pakowanie) **dopisz zwięzły wpis w sekcji [Dziennik postępów](#dziennik-post%C4%99p%C3%B3w)** (data, zakres zmian, zmienione pliki, wynik testów na Windows/Linux i status `Prometeus.exe`), aby kolejne czaty miały kompletną i aktualną referencję.

---

## 1. Cel projektu
**Prometeus** to wieloplatformowy program (Linux + Windows `.exe`) do wizualizacji struktur białek w 3D, ręcznego i automatycznego nakładania struktur oraz ręcznego tworzenia alignmentów strukturalno-sekwencyjnych dla silnie zdywergowanych rodzin białek.
Projekt łączy ergonomię dawnego **Accelrys Insight II** (niezależne okno sekwencji z płynnym przesuwaniem insercji myszką i sprzężonym kolorowaniem 3D ↔ sekwencja) oraz **SPDBV** (Control Panel z listą reszt i ligandów) w szybkim interfejsie zaprojektowanym pod pracę **jedna ręka na myszce, druga na klawiaturze**.

---

## 2. Środowiska robocze i ważne pułapki
Repozytorium główne znajduje się na serwerze Linux (`dywergencja:/home/ksteczk/Software/Prometeus`), podmontowanym w Windows jako `Z:\Software\Prometeus`.

- **Nie współdzielić jednego virtualenv między Linuxem i Windows:**
  - **Linux (`dywergencja`, Python 3.11.2)**: `/home/ksteczk/Software/Prometeus/.venv-linux` (uruchamianie: `./run_linux.sh`).
  - **Windows (Python 3.12 64-bit)**: `C:\tmp\Prometeus\.venv-win` (szybki lokalny SSD; katalogi robocze PyInstallera: `C:\tmp\Prometeus\build`, `C:\tmp\Prometeus\dist_stage`, `C:\tmp\Prometeus\dist`).
- **Pułapka na Windows**: gołe polecenie `python` w `PATH` wskazuje na stary Python 2.7 z MGLTools! Zawsze używaj `py -3.12` albo `C:\tmp\Prometeus\.venv-win\Scripts\python.exe`.
- **Kompilacja `.exe` na Windows**:
  ```powershell
  powershell -ExecutionPolicy Bypass -File z:\Software\Prometeus\packaging\build_win.ps1
  ```
  Skrypt buduje do `C:\tmp\Prometeus\dist_stage\Prometeus.exe` i kopiuje do `C:\tmp\Prometeus\dist\Prometeus.exe` oraz `Z:\Software\Prometeus\dist-win\Prometeus.exe` (jeśli plik nie jest zablokowany przez uruchomiony program).
- **Hidden imports w PyInstaller** ([packaging/prometeus.spec](packaging/prometeus.spec)):
  - `glcontext` i `moderngl` (dynamiczne backendy WGL/X11),
  - `numpy.core` i `numpy._core` (w NumPy 2.x rozszerzenie C++ `tmtools` ładuje dynamicznie `numpy.core.multiarray`),
  - `gemmi`, `tmtools`.

---

## 3. Stos technologiczny i architektura
- **Język i UI**: Python 3.11/3.12 + **PySide6 (Qt 6)**
- **Rendering 3D**: **ModernGL (OpenGL 3.3 Core)** w `QOpenGLWidget` + nakładka `QPainter` (`beginNativePainting()` / `endNativePainting()`, z uwzględnieniem `devicePixelRatioF()`)
- **Struktury i algorytmy**: `gemmi` (PDB/mmCIF), `tmtools` (natywne wiązania C++ do TM-align; konwencja transformacji: `coords @ res.u.T + res.t` nakłada pierwszy argument `mobile` na drugi `target`), `numpy` (Kabsch SVD, wektoryzowana geometria i picking).

Struktura katalogów:
```text
src/prometeus/
├── app.py                   # Punkt wejścia, QSurfaceFormat GL 3.3 Core, --version, --smoke-test
├── core/                    # Czysty model danych bez zależności od Qt/OpenGL
│   ├── constants.py         # Kolory pierwiastków, paleta 5x5, szybkie kolory 1-9, mapy AA
│   ├── bond_topology.py     # Topologia i rzędowość wiązań (1/2/3/4=aromatyczne) + ligandy
│   ├── structure.py         # Atom, Residue, ResidueState, ProteinStructure + cache NumPy render arrays
│   ├── alignment.py         # AlignmentModel (operacje Insight II, TM-align sync, eksport FASTA)
│   ├── superposition.py     # kabsch_superpose() + tmalign_superpose()
│   ├── commands.py          # Wzorzec Command + UndoStack + tracking dirty_structure_ids
│   ├── project.py           # ProjectState, Preferences, InteractionMode, SuperpositionSession
│   └── io/
│       ├── structure_io.py  # inspect_structure_file(), load_structures_from_file/_bytes()
│       └── project_io.py    # Zapis/odczyt archiwum .prometeus (ZIP: surowe PDB/CIF + manifest.json)
├── render/
│   ├── camera.py            # Pivot, obrót, pan, zoom, zsynchronizowany CPU/GLSL depth cue + slab, lasso 2D
│   ├── geometry.py          # Wektoryzowany Cα-trace, wiązania z rzędowością, nakładka, picking
│   └── gl_canvas.py         # MolCanvasWidget (cache VBO per struktura, in-place vbo.write, press-time picking)
└── ui/
    ├── main_window.py       # Główne okno z zakotwiczonym Canvasem 3D, paskiem 1-9, drag&drop, routingiem tematów
    ├── sequence_win.py      # Niezależne okno sekwencji (Insight II: LPM/ŚPM/PPM, zawijanie, bloki/litery, wybór ref)
    ├── control_panel.py     # Panel struktur, reszt (SPDBV) i ligandów z szybkim refresh_colors() / refresh_display()
    ├── popups.py            # Wyskakujące pod kursorem macierz 5x5 ('c') oraz listy ('d', 'h')
    └── dialogs.py           # LoadStructureDialog (wybór łańcuchów/ligandów) i PreferencesDialog
packaging/
├── prometus.spec            # Specyfikacja PyInstaller (--onefile, ukryte importy NumPy/ModernGL/tmtools/gemmi)
└── build_win.ps1            # Skrypt budujący Prometeus.exe na Windows
tests/                       # Testy pytest (uruchamiane na Windows i Linux z QT_QPA_PLATFORM=offscreen)
```

---

## 4. Testowanie
- **Windows**:
  ```powershell
  C:\tmp\Prometeus\.venv-win\Scripts\pytest.exe z:\Software\Prometeus\tests -v
  ```
- **Windows `.exe` smoke test** (sprawdza start Qt6/OpenGL, `gemmi` i `tmtools.tm_align` wewnątrz zamrożonej binarki):
  ```powershell
  Start-Process -FilePath "Z:\Software\Prometeus\dist-win\Prometeus.exe" -ArgumentList "--smoke-test" -Wait -PassThru
  ```
- **Linux (`dywergencja`)**:
  ```bash
  QT_QPA_PLATFORM=offscreen .venv-linux/bin/pytest tests -v
  ```

---

## 5. Dziennik postępów

### 2026-12-06 — Inicjalizacja projektu i pełne MVP
- Zbudowano pełną strukturę repozytorium (`pyproject.toml`, `.gitignore`, `.gitattributes`, `run_linux.sh`, `README.md`) oraz osobne środowiska `.venv-win` i `.venv-linux`.
- Zaimplementowano warstwę `core/` (parsowanie PDB/mmCIF przez `gemmi`, rzędowość wiązań, model alignmentu z 6 operacjami myszą w stylu Insight II, nakładanie Kabsch SVD i `tmtools` TM-align, stos Undo/Redo, zapis projektów `.prometeus` jako ZIP+JSON, eksport FASTA).
- Zaimplementowano silnik `render/` w ModernGL (linie bez kul atomów, rzędowość wiązań, pół-wiązania Cα, tło czarne, *depth cue* + *slab*, selekcja lassem ignorująca wygaszone/przycięte atomy, pivot pod ŚPM).
- Zaimplementowano `ui/` (główne okno z Canvasem 3D i paskiem kolorów `1–9`/`0`, niezależne okno sekwencji z zawijaniem i ciągnięciem przez zawinięte bloki, Control Panel z oddzielną sekcją ligandów, wyskakujące panele `c`/`d`/`h`, tryb `s` i `s -> a`, dialog wyboru łańcuchów i preferencji).
- Dodano 10 testów `pytest` i zbudowano `Prometeus.exe` przez PyInstaller.

### 2026-12-07 — Naprawa `numpy.core.multiarray` w `.exe`, likwidacja lagów i wybór referencji na sekwencji
- **Fix PyInstaller + NumPy 2.x**: dodano `collect_submodules("numpy.core")` oraz `collect_submodules("numpy._core")` do `packaging/prometeus.spec`, co naprawiło błąd `No module named 'numpy.core.multiarray'` przy uruchamianiu `TM-align` w `Prometeus.exe`. Wzmocniono `--smoke-test` w `app.py` o wywołanie `tmtools.tm_align` i `gemmi.read_pdb_string`.
- **Likwidacja opóźnień (lagów) przy kolorowaniu i przełączaniu `BB`/`SC`**:
  - Natychmiastowy picking na `mousePress` zamiast `mouseRelease` w trybach `Color`/`Display`/`Hide`/`Superpose` oraz cache widocznych atomów (`_pick_cache`).
  - Wektoryzacja NumPy śladu Cα i wszystkich wiązań pełnoatomowych (`get_render_arrays` w `structure.py`, `_build_all_atom_bond_vertices` i `collect_visible_pick_atoms` w `geometry.py`), cache VBO per struktura + nadpisywanie GPU bufora w miejscu (`vbo.write`), śledzenie `dirty_structure_ids`.
  - Aktualizacje komórek tabeli w miejscu w `ControlPanelWindow` (`refresh_colors()` i `refresh_display()`) oraz lekki routing tematów w `MainWindow._refresh_all()`.
- **Wybór referencji kliknięciem na sekwencję**:
  - Kliknięcie sekwencji w `SequenceWindow` natychmiast ustawia ją jako aktywną referencję (oznaczoną `*`), używaną również przy `auto_superpose_on_load`.
  - W trybie `s` (`SUPERPOSE`) kliknięcie sekwencji wybiera strukturę 1 (zieloną), strukturę 2 (pomarańczową) oraz po wciśnięciu `a` uruchamia TM-align.
- **Weryfikacja**: 14/14 testów `pytest` przeszło na Windows (`2.04s`) i Linux (`0.45s`), w tym testy zachowania istniejącego ręcznego alignmentu przy transferze TM-align (`test_tmalign_transfer_preserves_existing_manual_alignment`). `Prometeus.exe --version` i `--smoke-test` zwróciły kod wyjścia `0`.

### 2026-12-07 (cz. 2) — Eksport nałożonych struktur 3D do plików PDB
- Dodano funkcje `export_structure_pdb()` i `export_all_structures_pdb()` w `src/prometeus/core/io/structure_io.py` — zapisują każdą strukturę w jej bieżących współrzędnych po nakładaniu (`world_coords()`) z zachowaniem łańcuchów, numeracji reszt/kodów insercji, pierwiastków i ligandów (`HETATM`), z automatycznym unikaniem kolizji nazw plików.
- Dodano pozycję menu `File -> Export Superposed Structures (PDB)...` w `src/prometeus/ui/main_window.py` (wybór docelowego folderu, gotowe do wczytania w PyMOL).
- Dodano test `test_export_superposed_structures_pdb` w `tests/test_structure_io.py`.
- **Weryfikacja**: 15/15 testów `pytest` przeszło na Windows (`2.08s`) i Linux (`0.43s`); `Prometeus.exe` przebudowane i zweryfikowane (`--version` i `--smoke-test` kod wyjścia `0`).

### 2026-12-07 (cz. 3) — Dokumentacja `README.md`, wersjonowanie `v0.1.0` i publikacja na GitHub
- Rozbudowano `README.md` o pełny opis funkcji, instrukcje instalacji i uruchamiania ze źródeł (Linux/Windows), kompilacji `Prometeus.exe` przez PyInstaller, uruchamiania testów oraz kompletną ściągawkę skrótów i obsługi myszy.
- Uporządkowano historię commitów na gałęzi `main`, utworzono tag wersji `v0.1.0` i wypchnięto repozytorium do `git@github.com:ksteczk/Prometeus.git`.

### 2026-12-07 (cz. 4) — GitHub Actions CI & Releases (`v0.1.1`)
- Dodano workflow CI (`.github/workflows/ci.yml`) uruchamiający `pytest` na `ubuntu-latest` (Python 3.11/3.12) oraz `windows-latest` (Python 3.12).
- Dodano workflow dystrybucyjny (`.github/workflows/release.yml`), który przy każdym tagu `v*` automatycznie testuje, buduje samodzielne binarki `Prometeus.exe` (Windows) oraz `Prometeus-linux-x86_64.tar.gz` (Linux), weryfikuje je przez `--version` / `--smoke-test` i publikuje w **GitHub Releases**.
- - Zaktualizowano `README.md` o sekcję pobierania gotowych binarek, podbito wersję do `0.1.1` (`pyproject.toml`, `src/prometeus/__init__.py`), przebudowano lokalne `Prometeus.exe` i wypchnięto tag `v0.1.1`.
- Dodano informację o autorze i afiliacji (`Kamil Steczkiewicz`, IBB PAN) w `README.md` oraz plik `CITATION.cff` pod cytowania GitHub / Zenodo DOI.

### 2026-12-07 (cz. 5) — Globalne `Ctrl+S` i automatyczny zapis co 5 minut
- Dodano obsługę `Ctrl+S` (`save_project_quick()`) i `Ctrl+Shift+S` (`save_project_as_dialog()`) w globalnym filtrze klawiszy `MainWindow._handle_global_key`, dzięki czemu skrót działa z każdego okna (MainWindow, SequenceWindow, ControlPanel).
- Dodano automatyczny zapis projektu co 5 minut (`QTimer` + atomowy zapis przez plik `.tmp`, konfigurowalne w `Settings -> Preferences...`): zapisuje do `<projekt>.autosave.prometeus` (lub `~/.prometeus/autosave.prometeus` dla niezapisanego projektu) wyłącznie gdy nastąpiły zmiany.
- Dodano test `test_global_ctrl_s_and_autosave` w `tests/test_ui_smoke.py`.
- Podbite do wersji `0.1.2` (`pyproject.toml`, `src/prometeus/__init__.py`, `CITATION.cff`) i wypchnięty tag `v0.1.2` pod automatyczny Release.

### 2026-12-07 (cz. 6) — Blokada powielania okienek `c`/`d`/`h` przy przytrzymaniu klawisza i widoczny ślad lassa (`v0.1.3`)
- Zignorowano zdarzenia auto-repeat (`event.isAutoRepeat()`) dla skrótów trybów w `MainWindow._handle_global_key` oraz w `ColorMatrixPopup` / `DisplayModePopup` (`src/prometeus/ui/popups.py`), dodając bezpieczne zamykanie poprzedniego popupu (`_close_active_popup`) i powrót do `NAVIGATE` po wciśnięciu `Esc` w aktywnym popupie.
- Naprawiono zbieranie punktów lassa w `MolCanvasWidget.mouseMoveEvent()` (`src/prometeus/render/gl_canvas.py` — porównanie odległości od ostatniego punktu śladu `_lasso_points[-1]` zamiast per-event `dx, dy`) oraz poprawiono rysowanie konturu i zamykającej linii przerywanej w `_draw_overlay()`.
- Dodano test `test_popup_single_instance_esc_and_slow_lasso_points` w `tests/test_ui_smoke.py`; podbito wersję do `0.1.3` i wypchnięto tag `v0.1.3`.
