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

### 2026-12-07 (cz. 7) — Zestaw 15 ulepszeń UI/3D/wydajności (`v0.1.4` — lokalnie przed pushem)
- **Optymalizacja ładowania PDB (~500 KB+)**: jednorazowy odczyt i parsowanie pliku przez `load_structures_from_inspection()` (`structure_io.py`), indeksowane `_extract_sec_struct_map()`, usunięcie zbędnego `_ccd_bonds_for_residue()`, wektoryzacja NumPy w `infer_distance_bonds()` i wiązaniach H (`bond_topology.py`), oraz zmiana nagłówków tabel w `ControlPanelWindow` na `Fixed` + blokada sygnałów podczas przebudowy.
- **Usuwanie i widoczność obiektów**: klawisz `Del` (`DeleteResiduesCommand` + `prune_structure_residues()`) usuwa zaznaczone lassem reszty/struktury z projektu, przebudowując alignment i zapis `.prometeus` z obsługą `Ctrl+Z`; `Edit -> Remove Active Structure` oraz menu kontekstowe PPM na liście struktur i w `SequenceWindow`; `Show Only *` / `Show All` (`BatchStructureVisibilityCommand`) i `ALL BB On/Off` / `ALL SC On/Off` w Control Panelu i menu `View`.
- **Izolacja pary w `Superpose` (`s`)**: po wybraniu dwóch struktur (zielonej i pomarańczowej) pozostałe obiekty są czasowo ukrywane na czas nakładania do momentu wyjścia z trybu (`Esc` / zakończenia).
- **Sekwencja (`c` + `Ctrl`/`Shift`)**: `Ctrl + LMB` w trybie kolorowania maluje całą kolumnę alignmentu, a kolejne `Shift + LMB` zakres kolumn od kotwicy (`SequenceWindow`).
- **Kolorowanie Secondary Structure + Kabsch-Sander fallback**: przełącznik `User` ↔ `Secondary Structure` (domyślnie `Helix` czerwony, `Strand` żółty, `Coil` szary) z konfiguracją kolorów w `PreferencesDialog` i automatycznym wykrywaniem struktur drugorzędowych gdy brak rekordów `HELIX`/`SHEET`.
- **Nawigacja 3D, Depth Cue, Ortho, szerokość linii & AA**: zoom pod `LMB + RMB + ruch`, przełącznik projekcji ortograficznej (`Ortho`), Geometry Shader w `gl_canvas.py` do regulacji szerokości linii (`0.5–8.0 px`) i wygładzania (`AA`), odwrócone kółko dla grubości *depth cue*, `Ctrl + kółko` do przesuwania okna *depth cue* (`slab_offset`), `ŚPM` centruje pivot w środku *slab*.
- **HUD i pasek stanu**: zastąpiono nakładkę `QPainter` w `paintGL()` natywnym zielonym HUD-em (`QLabel`, `#4ade80`) i shaderem lassa w ModernGL; dodano dynamiczny podgląd aminokwasu pod kursorem (obiekt, łańcuch, numer, nazwa 3/1-literowa, atom), tryb i wersję programu (`Prometeus v0.1.4`) na dolnym pasku stanu oraz `Help -> About`.
- **Zmienione pliki**: `pyproject.toml`, `CITATION.cff`, `src/prometeus/__init__.py`, `app.py`, `core/{project,bond_topology,commands}.py`, `core/io/structure_io.py`, `render/{camera,geometry,gl_canvas}.py`, `ui/{main_window,sequence_win,control_panel,dialogs}.py`, `tests/test_new_features.py`.
- **Weryfikacja**: 24/24 testów `pytest` przeszło na Windows (`1.15s`) i Linux (`1.08s`); `python -m prometeus.app --smoke-test` (live OpenGL) kod `0`; przebudowane `Prometeus.exe` (`0.1.4`) przeszło `--version` i `--smoke-test` (kod `0`). Zmiany oczekują na testy użytkownika przed wypchnięciem na GitHub.

### 2026-12-07 (cz. 8) — Tryb `m` (Fit by Selection), tryb `f` + eksport DOCX (`draw_msa.py`), pełne sekwencje i import SPDBV (`v0.1.5` — lokalnie przed pushem)
- **Wygląd i domyślne ustawienia**: czarny tekst (`#111111`) na dolnym pasku stanu (tryb zachował osobne kolory per tryb), domyślnie `line_width = 2.0` oraz `orthographic = True`, usunięto `Ortho`/`Line`/`AA` z górnego paska (dostępne w `Preferences`), a etykieta `SS Color` przełącza się dynamicznie na `User Color`.
- **Tryb `m` (`Mark`) + `Fit by Selection`**: zaznaczanie bloków/reszt w `SequenceWindow` (outline + tealowy odcień, klik nazwy ustawia `*` ref), w `ControlPanelWindow` (przeciąganie po kolumnie `Group` z niebieskim tłem, `refresh_selection()`) oraz lassem w 3D (wszystko z `Ctrl` dodającym do zaznaczenia i tymczasowym podświetleniem na kolor TEAL w 3D przy pełnym obrocie). `Fit by Selection` (`BatchSuperposeCommand`) dopasowuje struktury do `*` referencji przez Kabscha (co-aligned kolumny lub równe liczności).
- **Sekwencje pełnej długości (`File -> Load Full-Length Sequences...`)**: dopasowanie FASTA do fragmentów 3D przez afiniczny algorytm Smitha-Watermana (`src/prometeus/core/full_length.py`), raport niedopasowanych sekwencji/obiektów, znaczek `F` przy nazwie na alignmencie oraz zapis mapowania w `.prometeus`.
- **Tryb `f` (`Figure`) + eksport publikacyjny DOCX (`src/prometeus/core/io/docx_export.py`)**: rząd klikalnych/przeciąganych kwadratów nad alignmentem do oznaczania bloków figury, eksport `.docx` przez `python-docx` w układzie zgodnym z `draw_msa.py` (z numeracją przerw na bazie pełnych sekwencji `F`, wierszami `sse`/`hydroph`/`polar`, progowaniem konserwacji, kolorami użytkownika lub czarno-białym, resztami katalitycznymi). Zależność `python-docx` dodana do `pyproject.toml` i `packaging/prometeus.spec` (`collect_all("docx")`).
- **Import projektu SPDBV (`File -> Import -> Import SPDBV Project...`)**: parser wielowarstwowych plików SPDBV (`src/prometeus/core/io/spdbv_io.py`: warstwy `SPDBVn`, widoczność `SPDBVi`/`SPDBVf`, kolory `SPDBVc`, alignment `SPDBVa`), aktywny wyłącznie dla pustego projektu (dodano także `File -> New Project`).
- **Weryfikacja**: 28/28 testów `pytest` przeszło na Windows (`1.63s`) i Linux (`1.76s`), w tym testy na `G:\Mój dysk\Projekt programu 3d\test_spdbv_project.pdb`; live OpenGL + `docx` `--smoke-test` kod `0`; przebudowane `Prometeus.exe` (`0.1.5`) przeszło `--version` i `--smoke-test` (kod `0`). Zmiany czekają lokalnie na testy przed wypchnięciem na GitHub.

### 2026-12-07 (cz. 9) — Kolorowanie całego białka, kolorowanie zaznaczenia (`Col` w Control Panelu) oraz ekran startowy `splashscreen.jpg` (lokalnie przed pushem)
- **Kolorowanie zaznaczenia i całego białka**:
  - Rozszerzono tabelę struktur w `ControlPanelWindow` (`src/prometeus/ui/control_panel.py`) o klikalną kolumnę `Col` (`_structure_swatch_info`, kliknięcie otwiera `QColorDialog` dla całego białka, `Shift` + klik resetuje do kolorów pierwiastków) oraz dodano akcje `Color Whole ...` / `Reset ... to Element Colors` w menu PPM listy struktur i w `SequenceWindow`.
  - Kliknięcie nagłówka `Col` nad tabelą reszt w Control Panelu koloruje bieżące zaznaczenie (`project.selected_residues`), a przy braku zaznaczenia — całe aktywne białko (`Shift` + klik resetuje do `Element`); dodano także analogiczne kolorowanie ligandów z nagłówka `Col` tabeli ligandów.
  - Dodano skróty w menu `Edit` (`Color Selected Residues...`, `Reset Selected Residues...`, `Color Active Structure...`, `Reset Active Structure...`) oraz `Ctrl` + kliknięcie szybkich kolorów `1–9`/`0` na górnym pasku dla całego białka `*` (`Shift` + klik maluje zaznaczenie).
- **Ekran startowy (`Splash Screen`) i okno `About`**:
  - Zoptymalizowano `G:\Mój dysk\Projekt programu 3d\splashscreen.jpg` (`2752x1536` -> `960x536`, `~136 KB`) do `src/prometeus/assets/splashscreen.jpg` i spakowano w `pyproject.toml` (`package-data`) oraz `packaging/prometeus.spec` (`datas`).
  - Dodano `PrometeusSplashScreen` (`src/prometeus/ui/splash.py`), maskujący statyczny podpis placeholderowy na dole grafiki i wyświetlający aktualną wersję programu, etapy ładowania oraz pasek postępu przy starcie `app.py` (min. ~1.2 s widoczności, pomijane w `--smoke-test`), a także przycięty baner w `Help -> About Prometeus`.
- **Weryfikacja**: 30/30 testów `pytest` przeszło na Windows (`3.03s`) i Linux (`2.03s`); `python -m prometeus.app --smoke-test` kod `0`; przebudowane `Prometeus.exe` przeszło `--version` i `--smoke-test` (kod `0`, w tym weryfikację ładowania `splashscreen.jpg` wewnątrz zamrożonej binarki). Zmiany czekają lokalnie na testy przed wypchnięciem na GitHub.

### 2026-12-07 (cz. 10) — Domyślny układ okien, zmiana nazwy struktury (PPM) oraz naprawa parsera SPDBV (`test_spdbv_project.pdb` i `super.pdb`)
- **Kafelkowy układ okien przy starcie**: dodano `MainWindow.arrange_default_layout()` wywoływany w `show_satellite_windows()` — ustawia `MainWindow` (Canvas 3D) u góry po lewej, `SequenceWindow` bezpośrednio pod nim u dołu po lewej, a `ControlPanelWindow` po prawej, w wyśrodkowanym obszarze roboczym (~78% × 84% ekranu, maks. 1380 × 880 px) zamiast pełnego ekranu (dodano też `QSizePolicy.Ignored` na `QStatusBar` i minimalną szerokość na `QToolBar`, aby okna mieściły się bez nakładania).
- **Zmiana nazwy struktury (`RenameStructureCommand`)**: dodano polecenie z pełną obsługą `Ctrl+Z` w `src/prometeus/core/commands.py` oraz akcję `Rename '...'...` w menu kontekstowym PPM w `ControlPanelWindow` i `SequenceWindow`.
- **Naprawa ładowania projektów SPDBV (`src/prometeus/core/io/spdbv_io.py` i `MainWindow.load_paths`)**:
  - Rozpoznano strukturę `SPDBVE`: w plikach SPDBV każda linia `TER` zajmuje jeden slot w `SPDBVf`/`SPDBVc`/`SPDBVa` (co powodowało przesunięcie indeksów po pierwszym łańcuchu w `1ICE`), `SPDBVa` ma 2 końcowe tokeny sterujące, `SPDBVi` przechowuje widoczność warstwy w 3. tokenie (`tok[2]`: widoczne w `super.pdb` to `1ICE`, `Q8IYW2`, `7n6g-FAP46`, pozostałe 15 ukrytych), a niealignowane reszty (`65535`, np. `HETATM HIS 707` w `4rbm`) nie unieważniają już całego alignmentu warstwy.
  - Dodano `is_spdbv_project_file()` oraz automatyczne rozpoznawanie projektów SPDBV podczas otwierania / przeciągania plików `.pdb` w `MainWindow.load_paths()` (zamiast scalania wszystkich warstw w jeden obiekt przez `gemmi`).
- **Weryfikacja**: 31/31 testów `pytest` przeszło na Windows (`2.78s`) i Linux (`2.21s`), w tym testy na `test_spdbv_project.pdb` (auto-detekcja 3 obiektów) i `super.pdb` (18 obiektów, widoczność, `4rbm` alignment); live `--smoke-test` kod `0`; przebudowane `Prometeus.exe` przeszło `--version` i `--smoke-test` (kod `0`). Zmiany czekają lokalnie przed pushem (wersja w repo: `v0.1.6` z cz. 9).

### 2026-12-11 — Zmiana kolejności ŚPM, łańcuchy niebiałkowe + Select All/None oraz Rebuild Missing Sidechains (lokalnie przed pushem)
- **Zmiana kolejności struktur ŚPM na obu listach**:
  - `SequenceCanvasWidget` (`src/prometeus/ui/sequence_win.py`) obsługuje przeciąganie nazwy struktury **ŚPM** (oraz LPM poza trybem `Superpose`) i emituje `ReorderStructuresCommand` z `topic="order"`.
  - `ControlPanelWindow` (`src/prometeus/ui/control_panel.py`) obsługuje przeciąganie wierszy **ŚPM** na `struct_table.viewport()`, synchronizując kolejność jednocześnie w `project.structures`, Control Panelu i `SequenceWindow` (z pełnym Undo/Redo).
- **Łańcuchy niebiałkowe i przyciski `Select All` / `Select None`**:
  - Rozszerzono `ChainSummary`, `inspect_structure_file()` i `_load_from_gemmi_structure()` (`src/prometeus/core/io/structure_io.py`) o wykrywanie łańcuchów nukleinowych (DNA/RNA, `chain_type="Nucleic"`), dzięki czemu niebiałkowe łańcuchy polimerowe pojawiają się na liście wyboru i nie są już wymuszane jako ligandy przy odznaczeniu.
  - W `LoadStructureDialog` (`src/prometeus/ui/dialogs.py`) dodano przyciski **`Select All`** i **`Select None`** oraz etykiety `[Protein]` / `[DNA/RNA]`.
- **Odbudowa brakujących łańcuchów bocznych (`Rebuild Missing Sidechains`)**:
  - Utworzono `src/prometeus/core/sidechain_rebuild.py` (`rebuild_missing_sidechains()` — wbudowany w NumPy packer rotamerowy oparty o dokładną geometrię NeRF w konwencji IUPAC dla wszystkich 20 aminokwasów, bibliotekę rotamerów zależną od kątów $(\phi, \psi)$ w stylu Dunbracka, wieloprzebiegową optymalizację parzystą ICM uwzględniającą zderzenia vdW, upakowanie hydrofobowe oraz wiązania wodorowe / mostki solne, a także lokalne dostrajanie $\chi_1$). Na odtwarzanej strukturze `1GEF` (108 reszt pozbawionych łańcuchów bocznych) osiąga `0` poważnych zderzeń `< 2.2 Å` w ~0,32 s.
  - Dodano odwracalne polecenie `RebuildSidechainsCommand` (`src/prometeus/core/commands.py`) oraz akcje w menu PPM Control Panelu, Sequence Window i `Edit -> Rebuild Missing Sidechains (Active Structure)`.
- **Weryfikacja**: 34/34 testów `pytest` przeszło na Windows (`3.63s`) i Linux (`2.78s`); `python -m prometeus.app --smoke-test` kod `0`; przebudowane `Prometeus.exe` przeszło `--version` i `--smoke-test` (kod `0`). Zmiany czekają lokalnie przed commitem/pushem.

### 2026-12-14 — Narzędzie `Improve Fit` (`Ctrl+I`) po TM-align / Kabschu z filtrem struktur drugorzędowych (`H` / `E` / `H+E` / `All`)
- **Algorytm (`src/prometeus/core/superposition.py`)**: dodano `improve_fit_superpose()` (oraz `ImproveFitResult`) obsługujący dwa tryby iteracyjnego dociągania transformacji sztywnej:
  - **`3d_dp` (w stylu SPDBV)**: rzadkie programowanie dynamiczne oparte o drzewo Fenwicka (zachowujące kolejność sekwencji, opcjonalnie wymuszające zgodną klasę `H`/`E`) z łagodnym zawężaniem progu odległości Cα i wieloprzebiegową optymalizacją Kabscha.
  - **`alignment`**: dociąganie po bieżących kolumnach alignmentu sekwencji z iteracyjnym odrzucaniem odstających pętli powyżej zadanego progu odległości.
  - Wsparcie wyboru zakresu reszt: `H + E` (helisy + nici), `E` (tylko β-nici), `H` (tylko α-helisy) oraz `ALL`.
- **UI i skrót `Ctrl+I` (`src/prometeus/ui/dialogs.py`, `src/prometeus/ui/main_window.py`)**:
  - Dodano okno dialogowe `ImproveFitDialog` z wyborem struktury ruchomej, referencyjnej, filtra SS, trybu parowania, progu odległości (`Å`) oraz opcjonalnej aktualizacji alignmentu.
  - Dodano pozycję **`Superpose -> Improve Fit... [Ctrl+I]`** oraz globalną obsługę skrótu `Ctrl+I`: w trybie `s` (`SUPERPOSE`) domyślnie optymalizuje strukturę niereferencyjną z pary na referencyjną (`*`), a poza trybem `s` — ostatnio nakładaną parę (`_last_superposed_pair`) z pełnym `Ctrl+Z`.
- **Weryfikacja**: 35/35 testów `pytest` przeszło na Windows (`4.91s`) i Linux (`3.68s`); `python -m prometeus.app --smoke-test` kod `0`; przebudowane `Prometeus.exe` przeszło `--version` i `--smoke-test` (kod `0`). Zmiany czekają lokalnie przed pushem na GitHub.

### 2026-12-14 (cz. 2) — Usuwanie pomylonych par w ręcznym Kabschu (`s`)
- W `MainWindow._on_canvas_superpose_click()` (`src/prometeus/ui/main_window.py`) kliknięcie atomu należącego już do zdefiniowanej pary w `sup.pairs` usuwa tę parę (bez utraty pozostałych wybranych par), a ponowne kliknięcie oczekującego pierwszego atomu (`pending_first_atom`) anuluje go.
- Dodano test `test_manual_kabsch_click_existing_pair_atom_removes_pair` w `tests/test_v015_features.py`.
- **Weryfikacja**: 36/36 testów `pytest` przeszło na Windows (`3.81s`) i Linux (`3.39s`); przebudowane `Prometeus.exe` przeszło `--version` i `--smoke-test` (kod `0`). Zmiany czekają lokalnie przed pushem na GitHub.

### 2026-12-15 — Zaznaczanie bloków `Shift+Click`, wyrazista paleta `'c'`, poziome przesuwanie zawiniętego alignmentu i dzielenie przerw/insercji LPM/PPM
- **Zaznaczanie całych domen przez `Shift+Click`**:
  - `ControlPanelWindow` (`src/prometeus/ui/control_panel.py`): kliknięcie komórki `Group` ustawia kotwicę (`_mark_anchor_row`, `_mark_anchor_base`), a kolejne kliknięcie z `Shift` zaznacza ciągły blok reszt między kotwicą a klikniętą resztą (`Ctrl` zachowuje wcześniejsze domeny); działa w trybach `MARK` i `NAVIGATE`.
  - `SequenceCanvasWidget` (`src/prometeus/ui/sequence_win.py`): w trybie `'m'` (`MARK`) kliknięcie komórki zapamiętuje kotwicę `_mark_anchor_cell` / `_mark_anchor_base`, a kolejne `Shift+Click` zaznacza prostokątny blok od kotwicy (`Ctrl` dodaje kolejną domenę).
- **Wyraziste kolory w palecie `'c'` (`src/prometeus/core/constants.py`)**: zastąpiono pastelowe odcienie w `PALETTE_5X5` (głównie dolne wiersze) nasyconymi, wysokokontrastowymi barwami lepiej odpowiadającymi próbnikom `QColorDialog` / `Col` oraz zsynchronizowano `QUICK_COLORS_1_TO_9` z pierwszymi 9 kolorami palety.
- **Zawsze widoczny poziomy pasek przewijania + przesuwanie fazy zawijania (`src/prometeus/ui/sequence_win.py`)**:
  - Ustawiono `Qt.ScrollBarAlwaysOn` dla poziomego paska przewijania i dodano `_wrap_col_offset` z przyciskami `◀` / `▶` (`nudge_horizontal`) obok pola `Wrap`. Pozwala to w trybie `Wrap` płynnie przesuwać kolumny alignmentu w lewo/prawo na złamaniach wierszy bez zmiany danych sekwencyjnych/FASTA.
- **Rozdzielanie przerw/insercji LPM/PPM (`src/prometeus/ui/sequence_win.py`)**: przeciąganie **LPM** i **PPM** na pustej komórce przerwy (`cell_val is None`) w `SequenceCanvasWidget.mousePressEvent` używa teraz `"lmb_res"` / `"rmb_res"` (dzieli przerwę w punkcie kliknięcia i przesuwa fragment jak sekwencję), podczas gdy **ŚPM** na przerwie nadal przesuwa cały spójny blok przerwy (`"mmb_gap"`).
- **Weryfikacja**: dodano testy `test_vivid_palette_saturation`, `test_shift_click_domain_mark_cp_and_seq` i `test_sequence_always_hbar_wrap_shift_and_gap_split_drag` w `tests/test_v015_features.py`. 39/39 testów `pytest` przeszło na Windows (`3.93s`) i Linux (`3.91s`), `python -m prometeus.app --smoke-test` kod `0`, a przebudowane `Z:\Software\Prometeus\dist-win\Prometeus.exe` przeszło `--version` i `--smoke-test` (kod `0`). Zmiany czekają lokalnie przed pushem na GitHub.
