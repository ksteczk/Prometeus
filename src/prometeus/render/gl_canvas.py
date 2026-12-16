"""PySide6 QOpenGLWidget + ModernGL 3D canvas with Insight II controls and depth-cue lasso."""

from __future__ import annotations

import html
import math

import moderngl
import numpy as np
from PySide6.QtCore import QElapsedTimer, QPointF, Qt, Signal
from PySide6.QtGui import QMouseEvent, QWheelEvent
from PySide6.QtOpenGLWidgets import QOpenGLWidget
from PySide6.QtWidgets import QLabel

from prometeus.core.constants import SUPERPOSE_COLOR_1, SUPERPOSE_COLOR_2
from prometeus.core.project import InteractionMode, ProjectState
from prometeus.render.camera import Camera, points_in_polygon
from prometeus.render.geometry import (
    build_overlay_line_vertices,
    build_structure_line_vertices,
    collect_visible_pick_atoms,
)

_VERT_SHADER = """
#version 330 core
in vec3 in_pos;
in vec3 in_color;

uniform mat4 u_view;
uniform mat4 u_proj;

out vec3 v_color;
out float v_eye_z;

void main() {
    vec4 eye = u_view * vec4(in_pos, 1.0);
    v_eye_z = eye.z;
    v_color = in_color;
    gl_Position = u_proj * eye;
}
"""

_GEOM_SHADER = """
#version 330 core
layout(lines) in;
layout(triangle_strip, max_vertices = 4) out;

in vec3 v_color[];
in float v_eye_z[];

uniform vec2 u_viewport;
uniform float u_line_width;
uniform int u_antialias;

out vec3 g_color;
out float g_eye_z;
out float g_edge_dist;
flat out float g_half_width;

void main() {
    vec4 p0 = gl_in[0].gl_Position;
    vec4 p1 = gl_in[1].gl_Position;
    vec3 c0 = v_color[0];
    vec3 c1 = v_color[1];
    float z0 = v_eye_z[0];
    float z1 = v_eye_z[1];

    if (p0.w <= 0.001 && p1.w <= 0.001) {
        return;
    }
    if (p0.w < 0.001) {
        float t = (0.001 - p0.w) / (p1.w - p0.w);
        p0 = mix(p0, p1, t);
        c0 = mix(c0, c1, t);
        z0 = mix(z0, z1, t);
    } else if (p1.w < 0.001) {
        float t = (0.001 - p1.w) / (p0.w - p1.w);
        p1 = mix(p1, p0, t);
        c1 = mix(c1, c0, t);
        z1 = mix(z1, z0, t);
    }

    vec2 vp = max(u_viewport, vec2(1.0, 1.0));
    vec2 ndc0 = p0.xy / p0.w;
    vec2 ndc1 = p1.xy / p1.w;
    vec2 s0 = (ndc0 * 0.5 + 0.5) * vp;
    vec2 s1 = (ndc1 * 0.5 + 0.5) * vp;

    vec2 d = s1 - s0;
    float seg_len = length(d);
    vec2 dir = (seg_len > 1e-4) ? (d / seg_len) : vec2(1.0, 0.0);
    vec2 nrm = vec2(-dir.y, dir.x);

    float hw = max(0.5, u_line_width * 0.5);
    float pad = (u_antialias != 0) ? 0.85 : 0.0;
    float ext = hw + pad;

    vec2 off_ndc = (nrm * ext * 2.0) / vp;
    vec2 off0 = off_ndc * p0.w;
    vec2 off1 = off_ndc * p1.w;

    g_half_width = hw;

    gl_Position = vec4(p0.xy - off0, p0.z, p0.w);
    g_color = c0;
    g_eye_z = z0;
    g_edge_dist = -ext;
    EmitVertex();

    gl_Position = vec4(p0.xy + off0, p0.z, p0.w);
    g_color = c0;
    g_eye_z = z0;
    g_edge_dist = ext;
    EmitVertex();

    gl_Position = vec4(p1.xy - off1, p1.z, p1.w);
    g_color = c1;
    g_eye_z = z1;
    g_edge_dist = -ext;
    EmitVertex();

    gl_Position = vec4(p1.xy + off1, p1.z, p1.w);
    g_color = c1;
    g_eye_z = z1;
    g_edge_dist = ext;
    EmitVertex();

    EndPrimitive();
}
"""

_FRAG_SHADER = """
#version 330 core
in vec3 g_color;
in float g_eye_z;
in float g_edge_dist;
flat in float g_half_width;

uniform float u_z_front;
uniform float u_z_back;
uniform int u_antialias;

out vec4 frag_color;

void main() {
    if (g_eye_z > u_z_front || g_eye_z < u_z_back) {
        discard;
    }
    float span = max(0.0001, u_z_front - u_z_back);
    float depth_cue = clamp((g_eye_z - u_z_back) / span, 0.0, 1.0);
    float alpha = 1.0;
    if (u_antialias != 0) {
        alpha = 1.0 - smoothstep(max(0.0, g_half_width - 0.5), g_half_width + 0.75, abs(g_edge_dist));
        if (alpha < 0.02) {
            discard;
        }
    }
    frag_color = vec4(g_color * depth_cue, alpha);
}
"""

_LASSO_VERT_SHADER = """
#version 330 core
in vec2 in_pos;
in float in_alpha;

uniform vec2 u_logical_size;
out float v_alpha;

void main() {
    vec2 sz = max(u_logical_size, vec2(1.0, 1.0));
    float nx = (in_pos.x / sz.x) * 2.0 - 1.0;
    float ny = 1.0 - (in_pos.y / sz.y) * 2.0;
    v_alpha = in_alpha;
    gl_Position = vec4(nx, ny, 0.0, 1.0);
}
"""

_LASSO_GEOM_SHADER = """
#version 330 core
layout(lines) in;
layout(triangle_strip, max_vertices = 4) out;

in float v_alpha[];
uniform vec2 u_viewport;
uniform float u_width;

out float g_alpha;

void main() {
    vec2 vp = max(u_viewport, vec2(1.0, 1.0));
    vec2 p0 = gl_in[0].gl_Position.xy;
    vec2 p1 = gl_in[1].gl_Position.xy;
    vec2 s0 = (p0 * 0.5 + 0.5) * vp;
    vec2 s1 = (p1 * 0.5 + 0.5) * vp;
    vec2 d = s1 - s0;
    float len = length(d);
    vec2 dir = (len > 1e-4) ? (d / len) : vec2(1.0, 0.0);
    vec2 nrm = vec2(-dir.y, dir.x);
    vec2 off = (nrm * u_width) / vp;

    gl_Position = vec4(p0 - off, 0.0, 1.0);
    g_alpha = v_alpha[0];
    EmitVertex();

    gl_Position = vec4(p0 + off, 0.0, 1.0);
    g_alpha = v_alpha[0];
    EmitVertex();

    gl_Position = vec4(p1 - off, 0.0, 1.0);
    g_alpha = v_alpha[1];
    EmitVertex();

    gl_Position = vec4(p1 + off, 0.0, 1.0);
    g_alpha = v_alpha[1];
    EmitVertex();

    EndPrimitive();
}
"""

_LASSO_FRAG_SHADER = """
#version 330 core
in float g_alpha;
out vec4 frag_color;

void main() {
    frag_color = vec4(0.0, 0.96, 0.96, g_alpha);
}
"""


class MolCanvasWidget(QOpenGLWidget):
    """Hardware-accelerated 3D protein line viewer with depth-cue, pivot, lasso, and picking."""

    atomColorClicked = Signal(str, int)         # (structure_id, residue_idx)
    atomDisplayClicked = Signal(str, int)       # (structure_id, residue_idx)
    atomSuperposeClicked = Signal(str, int, int)  # (structure_id, residue_idx, atom_idx)
    residueClicked = Signal(str, int)           # (structure_id, residue_idx)
    selectionChanged = Signal()
    statusMessage = Signal(str)
    hoverInfoChanged = Signal(str)
    cameraChanged = Signal()

    def __init__(self, project: ProjectState, parent=None) -> None:
        super().__init__(parent)
        self.project = project
        self.camera = Camera()

        self.ctx: moderngl.Context | None = None
        self.prog: moderngl.Program | None = None
        self.vbo: moderngl.Buffer | None = None
        self.vao: moderngl.VertexArray | None = None
        self._lasso_prog: moderngl.Program | None = None
        self._lasso_vbo: moderngl.Buffer | None = None
        self._lasso_vao: moderngl.VertexArray | None = None
        self._lasso_cap_bytes: int = 0

        self._vertex_count: int = 0
        self._geometry_dirty: bool = True
        self._dirty_struct_ids: set[str] | None = None  # None = rebuild all structures
        self._struct_vbo_cache: dict[str, np.ndarray] = {}
        self._pick_cache: tuple[np.ndarray, list[tuple[str, int, int]]] | None = None

        # Mouse interaction state
        self._last_pos: QPointF = QPointF()
        self._press_pos: QPointF = QPointF()
        self._mmb_moved: bool = False
        self._lmb_moved: bool = False
        self._chord_zooming: bool = False
        self._lasso_points: list[QPointF] = []
        self._is_lassoing: bool = False
        self._hover_timer = QElapsedTimer()
        self._hover_timer.start()
        self._last_hover_text: str = ""

        # Native Qt HUD overlay in top-left corner (immune to GL CoreProfile QPainter issues)
        self._hud_label = QLabel(self)
        self._hud_label.setAttribute(Qt.WA_TransparentForMouseEvents, True)
        self._hud_label.setTextFormat(Qt.RichText)
        self._hud_label.setStyleSheet(
            "QLabel { background-color: rgba(12, 16, 20, 215); color: #4ade80; "
            "border: 1px solid #2d6a4f; border-radius: 6px; padding: 4px 10px; "
            "font-family: 'Segoe UI', sans-serif; font-size: 12px; font-weight: bold; }"
        )
        self._hud_label.move(10, 10)
        self.update_hud()

        self.setFocusPolicy(Qt.StrongFocus)
        self.setMouseTracking(True)

    def invalidate_pick_cache(self) -> None:
        self._pick_cache = None

    def mark_geometry_dirty(self, structure_ids: set[str] | None = None) -> None:
        if structure_ids is None:
            self._dirty_struct_ids = None
        elif self._geometry_dirty:
            if self._dirty_struct_ids is not None:
                self._dirty_struct_ids.update(structure_ids)
        else:
            self._dirty_struct_ids = set(structure_ids)
        self._geometry_dirty = True
        self.update_hud()
        self.update()

    def update_hud(self) -> None:
        text = self._hud_text()
        if not text:
            self._hud_label.setVisible(False)
            return
        escaped = html.escape(text)
        if self.project.mode == InteractionMode.COLOR:
            rgb = self.project.active_color or (220, 220, 220)
            swatch = (
                f"<span style='background-color: rgb({rgb[0]},{rgb[1]},{rgb[2]}); "
                f"color: rgb({rgb[0]},{rgb[1]},{rgb[2]}); border: 1px solid #ffffff;'>"
                f"&nbsp;&nbsp;</span>&nbsp;"
            )
            self._hud_label.setText(swatch + escaped)
        else:
            self._hud_label.setText(escaped)
        self._hud_label.adjustSize()
        self._hud_label.setVisible(True)

    def resizeEvent(self, event) -> None:
        super().resizeEvent(event)
        self._hud_label.adjustSize()

    def fit_view(self) -> None:
        pts_list = [
            st.world_coords()
            for st in self.project.structures
            if self.project.is_structure_rendered(st) and len(st.world_coords()) > 0
        ]
        if pts_list:
            self.camera.fit_points(np.vstack(pts_list))
        else:
            self.camera.fit_points(np.zeros((0, 3), dtype=np.float64))
        self.cameraChanged.emit()
        self.update()

    def reset_pivot_to_center_of_mass(self) -> None:
        self.camera.pivot = self.project.center_of_visible_structures()
        self.camera.slab_offset = 0.0
        self.cameraChanged.emit()
        self.statusMessage.emit("Pivot reset to center of mass of visible structures")
        self.update()

    # ------------------------------------------------------------------
    # OpenGL Lifecycle
    # ------------------------------------------------------------------

    def initializeGL(self) -> None:
        self.ctx = moderngl.create_context()
        self.prog = self.ctx.program(
            vertex_shader=_VERT_SHADER,
            geometry_shader=_GEOM_SHADER,
            fragment_shader=_FRAG_SHADER,
        )
        self._lasso_prog = self.ctx.program(
            vertex_shader=_LASSO_VERT_SHADER,
            geometry_shader=_LASSO_GEOM_SHADER,
            fragment_shader=_LASSO_FRAG_SHADER,
        )
        self._geometry_dirty = True

    def _rebuild_buffers(self) -> None:
        if self.ctx is None or self.prog is None:
            return

        valid_ids = {st.id for st in self.project.structures}
        for stale_id in [k for k in self._struct_vbo_cache if k not in valid_ids]:
            del self._struct_vbo_cache[stale_id]

        in_sup = self.project.mode == InteractionMode.SUPERPOSE
        in_mark = self.project.mode == InteractionMode.MARK
        prefs = self.project.preferences
        ss_colors = (prefs.ss_helix_color, prefs.ss_strand_color, prefs.ss_coil_color)
        rebuild_all = in_sup or in_mark or (self._dirty_struct_ids is None)
        dirty_ids = self._dirty_struct_ids

        marked_by_struct: dict[str, set[int]] = {}
        if in_mark and self.project.selected_residues:
            for sid, r_idx in self.project.selected_residues:
                marked_by_struct.setdefault(sid, set()).add(r_idx)

        chunks: list[np.ndarray] = []
        for st in self.project.structures:
            if not self.project.is_structure_rendered(st):
                self._struct_vbo_cache.pop(st.id, None)
                continue
            if rebuild_all or (dirty_ids is not None and st.id in dirty_ids) or (st.id not in self._struct_vbo_cache):
                override_rgb = None
                if in_sup:
                    if st.id == self.project.superpose.struct1_id:
                        override_rgb = SUPERPOSE_COLOR_1
                    elif st.id == self.project.superpose.struct2_id:
                        override_rgb = SUPERPOSE_COLOR_2
                self._struct_vbo_cache[st.id] = build_structure_line_vertices(
                    st,
                    override_rgb,
                    color_scheme=prefs.color_scheme,
                    ss_colors=ss_colors,
                    ignore_visibility=True,
                    marked_res_indices=marked_by_struct.get(st.id) if in_mark else None,
                )
            arr = self._struct_vbo_cache[st.id]
            if len(arr) > 0:
                chunks.append(arr)

        ov = build_overlay_line_vertices(self.project)
        if len(ov) > 0:
            chunks.append(ov)

        if not chunks:
            data = np.zeros((0, 6), dtype=np.float32)
        else:
            data = chunks[0] if len(chunks) == 1 else np.vstack(chunks)

        new_count = int(len(data))
        if new_count > 0 and self.vbo is not None and self._vertex_count == new_count:
            self.vbo.write(data.tobytes())
        else:
            if self.vao is not None:
                self.vao.release()
                self.vao = None
            if self.vbo is not None:
                self.vbo.release()
                self.vbo = None
            self._vertex_count = new_count
            if new_count > 0:
                self.vbo = self.ctx.buffer(data.tobytes())
                self.vao = self.ctx.vertex_array(self.prog, [(self.vbo, "3f 3f", "in_pos", "in_color")])

        self._dirty_struct_ids = set()
        self._geometry_dirty = False

    def _render_lasso_gl(self, w_phys: int, h_phys: int, dpr: float) -> None:
        if self.ctx is None or self._lasso_prog is None:
            return
        if not self._is_lassoing or len(self._lasso_points) < 2:
            return

        pts = self._lasso_points
        n_segs = len(pts) - 1
        # Solid polyline + dashed/translucent closing line back to start
        buf = np.empty((n_segs * 2 + 2, 3), dtype=np.float32)
        for i in range(n_segs):
            p0, p1 = pts[i], pts[i + 1]
            buf[2 * i] = (float(p0.x()), float(p0.y()), 0.95)
            buf[2 * i + 1] = (float(p1.x()), float(p1.y()), 0.95)
        buf[-2] = (float(pts[-1].x()), float(pts[-1].y()), 0.50)
        buf[-1] = (float(pts[0].x()), float(pts[0].y()), 0.50)

        raw = buf.tobytes()
        if self._lasso_vbo is None or len(raw) > self._lasso_cap_bytes:
            if self._lasso_vao is not None:
                self._lasso_vao.release()
            if self._lasso_vbo is not None:
                self._lasso_vbo.release()
            cap = max(len(raw), 4096)
            self._lasso_vbo = self.ctx.buffer(reserve=cap)
            self._lasso_vao = self.ctx.vertex_array(self._lasso_prog, [(self._lasso_vbo, "2f 1f", "in_pos", "in_alpha")])
            self._lasso_cap_bytes = cap
        self._lasso_vbo.write(raw)

        self.ctx.disable(moderngl.DEPTH_TEST)
        self.ctx.enable(moderngl.BLEND)
        self.ctx.blend_func = (moderngl.SRC_ALPHA, moderngl.ONE_MINUS_SRC_ALPHA)
        self._lasso_prog["u_logical_size"].value = (float(max(1, self.width())), float(max(1, self.height())))
        self._lasso_prog["u_viewport"].value = (float(w_phys), float(h_phys))
        self._lasso_prog["u_width"].value = float(2.0 * dpr)
        if self._lasso_vao is not None:
            self._lasso_vao.render(moderngl.LINES, vertices=len(buf))

    def paintGL(self) -> None:
        if self.ctx is None or self.prog is None:
            return

        if self._geometry_dirty:
            self._rebuild_buffers()

        fbo = self.ctx.detect_framebuffer()
        fbo.use()
        dpr = self.devicePixelRatioF()
        w_phys = max(1, int(round(self.width() * dpr)))
        h_phys = max(1, int(round(self.height() * dpr)))
        fbo.viewport = (0, 0, w_phys, h_phys)

        prefs = self.project.preferences
        self.ctx.clear(0.0, 0.0, 0.0, 1.0)
        self.ctx.enable(moderngl.DEPTH_TEST)
        self.ctx.multisample = bool(prefs.antialiasing)
        if prefs.antialiasing:
            self.ctx.enable(moderngl.BLEND)
            self.ctx.blend_func = (moderngl.SRC_ALPHA, moderngl.ONE_MINUS_SRC_ALPHA)
        else:
            self.ctx.disable(moderngl.BLEND)

        if self.vao is not None and self._vertex_count > 0:
            aspect = max(1e-4, self.width() / float(max(1, self.height())))
            view = self.camera.view_matrix().astype(np.float32)
            proj = self.camera.projection_matrix(aspect).astype(np.float32)
            # ModernGL expects column-major bytes; transpose numpy row-major matrices
            self.prog["u_view"].write(view.T.tobytes())
            self.prog["u_proj"].write(proj.T.tobytes())
            self.prog["u_viewport"].value = (float(w_phys), float(h_phys))
            self.prog["u_line_width"].value = float(max(0.5, prefs.line_width) * dpr)
            self.prog["u_antialias"].value = 1 if prefs.antialiasing else 0
            self.prog["u_z_front"].value = float(self.camera.z_front)
            self.prog["u_z_back"].value = float(self.camera.z_back)
            self.vao.render(moderngl.LINES)

        self._render_lasso_gl(w_phys, h_phys, dpr)

    def _hud_text(self) -> str:
        mode = self.project.mode
        if mode == InteractionMode.NAVIGATE:
            n_sel = len(self.project.selected_residues)
            return (
                "Mode: Navigate (RMB rotate | LMB+RMB zoom | LMB lasso | MMB pivot/pan)"
                f"{f'  |  Selected: {n_sel}' if n_sel else ''}"
            )
        if mode == InteractionMode.COLOR:
            col_desc = "Element [0]" if self.project.active_color is None else f"RGB{self.project.active_color}"
            return f"Mode: Color [c] — {col_desc} (LMB click atom/seq | 1-9, 0 | Esc exit)"
        if mode == InteractionMode.DISPLAY:
            return f"Mode: Display [d] — {self.project.active_display_aspect} (LMB click atom | Esc exit)"
        if mode == InteractionMode.HIDE:
            return f"Mode: Hide [h] — {self.project.active_display_aspect} (LMB click atom | Esc exit)"
        if mode == InteractionMode.MARK:
            n_sel = len(self.project.selected_residues)
            return f"Mode: Mark [m] — Selected: {n_sel} (Drag Seq/Control/3D, Ctrl adds | Click name: set * ref | Esc exit)"
        if mode == InteractionMode.FIGURE:
            n_blocks = len(self.project.alignment.figure_blocks())
            return f"Mode: Figure [f] — {n_blocks} block(s) (Click/drag squares above alignment | Esc exit)"
        if mode == InteractionMode.SUPERPOSE:
            sup = self.project.superpose
            if sup.struct1_id is None:
                return "Mode: Superpose [s] — Click structure 1 (Green)"
            if sup.struct2_id is None:
                return "Mode: Superpose [s] — Click structure 2 (Orange)"
            if sup.awaiting_auto_click:
                return "Mode: Superpose [s -> a] — Click mobile structure to auto-align (TM-align)"
            n_pairs = len(sup.pairs)
            hint = "Click alternating atoms to pair | Press 'a' + click for TM-align"
            if n_pairs >= 3:
                hint = f"Pairs: {n_pairs} — Press Enter to superpose (Kabsch) | 'a'+click TM-align"
            elif sup.pending_first_atom is not None:
                hint = f"Pairs: {n_pairs} — Click matching atom on other structure"
            return f"Mode: Superpose [s] — {hint}"
        return ""

    # ------------------------------------------------------------------
    # Picking & Lasso
    # ------------------------------------------------------------------

    def _get_pick_atoms(self) -> tuple[np.ndarray, list[tuple[str, int, int]]]:
        if self._pick_cache is None:
            self._pick_cache = collect_visible_pick_atoms(self.project)
        return self._pick_cache

    def _pick_nearest_atom(self, pos: QPointF, max_px: float = 14.0) -> tuple[str, int, int] | None:
        coords, meta = self._get_pick_atoms()
        if len(coords) == 0:
            return None
        pts_2d, depth_t, valid = self.camera.project_points(coords, self.width(), self.height())
        thresh = self.project.preferences.lasso_visibility_threshold
        visible_mask = valid & (depth_t >= thresh)
        if not np.any(visible_mask):
            return None

        dx = pts_2d[:, 0] - pos.x()
        dy = pts_2d[:, 1] - pos.y()
        d2 = dx * dx + dy * dy
        # Slightly prefer closer-to-camera atoms when overlapping within pick radius
        cand = np.where(visible_mask & (d2 <= max_px * max_px))[0]
        if len(cand) == 0:
            return None
        # Choose minimum distance; tie-break by highest depth_t (closest to viewer)
        best = cand[int(np.argmin(d2[cand] - depth_t[cand] * 2.0))]
        return meta[int(best)]

    def _apply_lasso_selection(self, additive: bool) -> None:
        if len(self._lasso_points) < 3:
            return
        coords, meta = self._get_pick_atoms()
        new_sel: set[tuple[str, int]] = set(self.project.selected_residues) if additive else set()
        if len(coords) > 0:
            pts_2d, depth_t, valid = self.camera.project_points(coords, self.width(), self.height())
            thresh = self.project.preferences.lasso_visibility_threshold
            poly = np.array([[p.x(), p.y()] for p in self._lasso_points], dtype=np.float64)
            in_poly = points_in_polygon(pts_2d, poly)
            hit_indices = np.where(valid & (depth_t >= thresh) & in_poly)[0]
            for idx in hit_indices:
                sid, r_idx, _a_idx = meta[int(idx)]
                new_sel.add((sid, r_idx))
        self.project.selected_residues = new_sel
        self.mark_geometry_dirty(structure_ids=set())
        self.selectionChanged.emit()
        if new_sel:
            active_id = self.project.active_structure_id
            active_hits = sorted(r for s, r in new_sel if s == active_id)
            if active_hits:
                self.residueClicked.emit(active_id, active_hits[0])
            else:
                first_sid, first_r = next(iter(sorted(new_sel)))
                self.residueClicked.emit(first_sid, first_r)

    # ------------------------------------------------------------------
    # Mouse & Wheel Events
    # ------------------------------------------------------------------

    def _format_hover_info(self, hit: tuple[str, int, int] | None) -> str:
        if hit is None:
            return ""
        sid, r_idx, a_idx = hit
        st = self.project.structure_by_id(sid)
        if st is None or not (0 <= r_idx < len(st.residues)) or not (0 <= a_idx < len(st.atoms)):
            return ""
        res = st.residues[r_idx]
        atom = st.atoms[a_idx]
        ins = res.ins_code.strip()
        one = "Ligand" if res.is_ligand else res.one_letter
        return f"{st.name} | Chain {res.chain_id} | {res.res_name} {res.seq_num}{ins} ({one}) | {atom.name}"

    def _emit_hover(self, text: str) -> None:
        if text != self._last_hover_text:
            self._last_hover_text = text
            self.hoverInfoChanged.emit(text)

    def leaveEvent(self, event) -> None:
        self._emit_hover("")
        super().leaveEvent(event)

    def mousePressEvent(self, event: QMouseEvent) -> None:
        self._last_pos = event.position()
        self._press_pos = event.position()
        btn = event.button()
        buttons = event.buttons()
        if (buttons & Qt.LeftButton) and (buttons & Qt.RightButton):
            # LMB + RMB zoom chord cancels lasso and skips press-time picking
            self._chord_zooming = True
            self._is_lassoing = False
            self._lasso_points.clear()
            self.update()
            event.accept()
            return

        if btn == Qt.MiddleButton:
            self._mmb_moved = False
        elif btn == Qt.LeftButton:
            self._lmb_moved = False
            self._chord_zooming = False
            mode = self.project.mode
            if mode in (InteractionMode.NAVIGATE, InteractionMode.MARK):
                self._is_lassoing = True
                self._lasso_points = [event.position()]
            elif mode == InteractionMode.FIGURE:
                pass
            else:
                # Immediate press-time picking for zero-lag Color / Display / Hide / Superpose clicks
                hit = self._pick_nearest_atom(event.position())
                if hit is not None:
                    sid, r_idx, a_idx = hit
                    if mode == InteractionMode.COLOR:
                        self.atomColorClicked.emit(sid, r_idx)
                    elif mode in (InteractionMode.DISPLAY, InteractionMode.HIDE):
                        self.atomDisplayClicked.emit(sid, r_idx)
                    elif mode == InteractionMode.SUPERPOSE:
                        self.atomSuperposeClicked.emit(sid, r_idx, a_idx)
        event.accept()

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        pos = event.position()
        dx = pos.x() - self._last_pos.x()
        dy = pos.y() - self._last_pos.y()
        self._last_pos = pos

        buttons = event.buttons()
        both_left_right = bool(buttons & Qt.LeftButton) and bool(buttons & Qt.RightButton)

        if both_left_right:
            self._chord_zooming = True
            self._is_lassoing = False
            self._lasso_points.clear()
            self.camera.zoom_factor(math.exp(-dy * 0.01))
            self.cameraChanged.emit()
            self.update()
            return

        if buttons == Qt.NoButton:
            if not self._hover_timer.isValid() or self._hover_timer.elapsed() >= 25:
                self._hover_timer.restart()
                self._emit_hover(self._format_hover_info(self._pick_nearest_atom(pos)))
            return

        if buttons & Qt.RightButton:
            if not self._chord_zooming:
                self.camera.rotate_drag(dx, dy)
                self.update()
            return

        if buttons & Qt.MiddleButton:
            dist = math.hypot(pos.x() - self._press_pos.x(), pos.y() - self._press_pos.y())
            if dist >= 4.0:
                self._mmb_moved = True
                self.camera.pan_drag(dx, dy, self.height())
                self.update()
            return

        if buttons & Qt.LeftButton:
            if self._chord_zooming:
                return
            dist = math.hypot(pos.x() - self._press_pos.x(), pos.y() - self._press_pos.y())
            if dist >= 4.0:
                self._lmb_moved = True
            if self._is_lassoing and self.project.mode in (InteractionMode.NAVIGATE, InteractionMode.MARK):
                if not self._lasso_points:
                    self._lasso_points.append(pos)
                else:
                    last_pt = self._lasso_points[-1]
                    if math.hypot(pos.x() - last_pt.x(), pos.y() - last_pt.y()) >= 3.0:
                        self._lasso_points.append(pos)
                        self.update()
            return

    def mouseReleaseEvent(self, event: QMouseEvent) -> None:
        btn = event.button()
        pos = event.position()

        if btn in (Qt.LeftButton, Qt.RightButton) and self._chord_zooming:
            self._is_lassoing = False
            self._lasso_points.clear()
            if not (event.buttons() & (Qt.LeftButton | Qt.RightButton)):
                self._chord_zooming = False
            self.update()
            event.accept()
            return

        if btn == Qt.MiddleButton and not self._mmb_moved:
            hit = self._pick_nearest_atom(pos)
            if hit is not None:
                sid, r_idx, a_idx = hit
                st = self.project.structure_by_id(sid)
                if st is not None:
                    world = st.world_coords()
                    self.camera.pivot = world[a_idx].copy()
                    self.camera.slab_offset = 0.0
                    self.cameraChanged.emit()
                    self.statusMessage.emit(f"Pivot set to {st.name}:{st.residue_label(r_idx)} {st.atoms[a_idx].name}")
                    self.update()
            event.accept()
            return

        if btn == Qt.LeftButton:
            additive = bool(event.modifiers() & (Qt.ShiftModifier | Qt.ControlModifier))
            mode = self.project.mode
            if mode in (InteractionMode.NAVIGATE, InteractionMode.MARK):
                if self._is_lassoing and self._lmb_moved and len(self._lasso_points) >= 3:
                    self._apply_lasso_selection(additive=additive)
                else:
                    hit = self._pick_nearest_atom(pos)
                    if hit is not None:
                        sid, r_idx, _ = hit
                        new_sel = set(self.project.selected_residues) if additive else set()
                        key = (sid, r_idx)
                        if additive and key in new_sel:
                            new_sel.remove(key)
                        else:
                            new_sel.add(key)
                        self.project.selected_residues = new_sel
                    elif not additive:
                        self.project.selected_residues.clear()
                    self.selectionChanged.emit()
                    if hit is not None:
                        self.residueClicked.emit(hit[0], hit[1])
                self._is_lassoing = False
                self._lasso_points.clear()
                self.mark_geometry_dirty(structure_ids=None if mode == InteractionMode.MARK else set())
            event.accept()
            return

    def wheelEvent(self, event: QWheelEvent) -> None:
        delta = event.angleDelta().y()
        if delta == 0:
            delta = event.pixelDelta().y()
        if delta == 0:
            return
        steps = delta / 120.0
        mods = event.modifiers()
        if mods & Qt.ShiftModifier:
            self.camera.zoom_factor(0.90 ** steps)
        elif mods & Qt.ControlModifier:
            # Shift the depth-cue slab center forward/backward along view Z
            step_angstroms = max(0.5, self.camera.slab_half * 0.12)
            self.camera.shift_slab(steps * step_angstroms)
        else:
            # Inverted wheel direction for depth cue / slab thickness
            self.camera.adjust_slab(1.10 ** steps)
        self.cameraChanged.emit()
        self.update()
        event.accept()

    def closeEvent(self, event) -> None:
        if self.ctx is not None:
            self.makeCurrent()
            if self.vao is not None:
                self.vao.release()
            if self.vbo is not None:
                self.vbo.release()
            if self.prog is not None:
                self.prog.release()
            if self._lasso_vao is not None:
                self._lasso_vao.release()
            if self._lasso_vbo is not None:
                self._lasso_vbo.release()
            if self._lasso_prog is not None:
                self._lasso_prog.release()
            self.doneCurrent()
        super().closeEvent(event)
