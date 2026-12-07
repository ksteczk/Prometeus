"""Constants, color palettes, element colors, and residue mappings for Prometeus."""

from __future__ import annotations

RGB = tuple[int, int, int]

# Default element RGB colors (0-255) on black canvas
ELEMENT_COLORS: dict[str, RGB] = {
    "C": (255, 255, 255),     # white
    "O": (255, 60, 60),       # red
    "N": (70, 130, 255),      # blue
    "S": (255, 230, 50),      # yellow
    "H": (0, 210, 210),       # teal
    "D": (0, 210, 210),       # teal (deuterium)
    "P": (255, 165, 0),       # orange
    "SE": (255, 165, 50),     # selenium
    "F": (100, 235, 110),
    "CL": (100, 235, 110),
    "BR": (195, 95, 60),
    "I": (180, 90, 220),
    "FE": (255, 130, 40),
    "MG": (140, 230, 160),
    "ZN": (150, 210, 255),
    "CA": (140, 230, 160),
    "MN": (190, 140, 255),
    "CU": (225, 140, 90),
    "NA": (160, 150, 255),
    "K": (170, 130, 255),
}
DEFAULT_ELEMENT_COLOR: RGB = (200, 120, 255)

# 5x5 color matrix shown in 'c' mode (24 high-contrast colors on black + None for [0] Reset)
PALETTE_5X5: list[RGB | None] = [
    # Row 1: vivid primaries / Insight II staples
    (255, 70, 70),     # 1: Red
    (70, 230, 90),     # 2: Green
    (70, 150, 255),    # 3: Blue
    (255, 230, 60),    # 4: Yellow
    (0, 225, 225),     # 5: Cyan
    # Row 2: vibrant secondaries
    (235, 80, 235),    # 6: Magenta
    (255, 155, 40),    # 7: Orange
    (175, 120, 255),   # 8: Violet
    (255, 135, 185),   # 9: Pink
    (165, 245, 70),    # Lime
    # Row 3: bright / pastel high-contrast
    (255, 195, 110),   # Peach
    (110, 240, 200),   # Mint
    (125, 205, 255),   # Sky
    (220, 175, 255),   # Lavender
    (255, 250, 155),   # Pale Yellow
    # Row 4: deeper saturated tones (still clear on black)
    (220, 50, 110),    # Crimson / Rose
    (45, 175, 130),    # Emerald
    (95, 105, 240),    # Indigo
    (215, 130, 50),    # Amber / Ochre
    (155, 75, 210),    # Purple
    # Row 5: neutrals + reset
    (245, 245, 245),   # White
    (190, 195, 205),   # Light Gray
    (130, 138, 150),   # Medium Gray
    (210, 190, 150),   # Sand / Tan
    None,              # Slot 25: Reset to element colors (key '0')
]

# Predefined colors mapped to keys 1-9 in 'c' mode (also shown on main toolbar)
QUICK_COLORS_1_TO_9: list[RGB] = [
    (255, 70, 70),     # 1: Red
    (70, 230, 90),     # 2: Green
    (70, 150, 255),    # 3: Blue
    (255, 230, 60),    # 4: Yellow
    (0, 225, 225),     # 5: Cyan
    (235, 80, 235),    # 6: Magenta
    (255, 155, 40),    # 7: Orange
    (175, 120, 255),   # 8: Violet
    (255, 135, 185),   # 9: Pink
]

# Temporary colors used in superposition ('s') and Mark ('m') modes
SUPERPOSE_COLOR_1: RGB = (60, 235, 90)    # Green (first picked structure)
SUPERPOSE_COLOR_2: RGB = (255, 160, 40)   # Orange (second picked structure)
MARK_COLOR_TEAL: RGB = (0, 220, 220)      # Teal highlight for selected residues in Mark mode

# Standard 3-letter to 1-letter amino acid code mapping
AA_3TO1: dict[str, str] = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "CYX": "C",
    "CYM": "C",
    "CSS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLH": "E",
    "GLY": "G",
    "HIS": "H",
    "HSD": "H",
    "HSE": "H",
    "HSP": "H",
    "HID": "H",
    "HIE": "H",
    "HIP": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "LYN": "K",
    "MET": "M",
    "MSE": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
    "SEC": "U",
    "PYL": "O",
    "ASH": "D",
    "ARN": "R",
    "ASX": "B",
    "GLX": "Z",
    "UNK": "X",
}

STANDARD_PROTEIN_RESIDUES: frozenset[str] = frozenset(AA_3TO1.keys())

BACKBONE_ATOM_NAMES: frozenset[str] = frozenset({
    "N", "CA", "C", "O", "OXT",
    "H", "HN", "HA", "HA2", "HA3", "H1", "H2", "H3", "HT1", "HT2", "HT3",
})

WATER_RESIDUE_NAMES: frozenset[str] = frozenset({"HOH", "WAT", "DOD", "H2O", "OH2"})

# Covalent radii in Angstroms for distance-based bond inference
COVALENT_RADII: dict[str, float] = {
    "H": 0.31,
    "D": 0.31,
    "C": 0.76,
    "N": 0.71,
    "O": 0.66,
    "F": 0.57,
    "P": 1.07,
    "S": 1.05,
    "CL": 1.02,
    "BR": 1.20,
    "I": 1.39,
    "SE": 1.20,
    "B": 0.84,
    "SI": 1.11,
    "FE": 1.32,
    "MG": 1.41,
    "ZN": 1.22,
    "CA": 1.76,
    "MN": 1.39,
    "CU": 1.32,
    "NA": 1.66,
    "K": 2.03,
}
DEFAULT_COVALENT_RADIUS: float = 0.80


def element_color(element: str) -> RGB:
    """Return default RGB color tuple (0-255) for an element symbol."""
    return ELEMENT_COLORS.get(element.strip().upper(), DEFAULT_ELEMENT_COLOR)
