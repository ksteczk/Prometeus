"""PySide6 QOpenGLWidget + ModernGL 3D canvas with Insight II controls and depth-cue lasso."""

from __future__ import annotations

import math

import moderngl
import numpy as np
from PySide6.QtCore import QPointF, Qt, Signal
from PySide6.QtGui import QColor, QFont, QMouseEvent, QPainter, QPainterPath, QPen, QWheelEvent
from PySide6.QtOpenGLWidgets import QOpenGLWidget

from prometeus.core.constants import QUICK_COLORS_1_TO_9, RGB, SUPERPOSE_COLOR_1, SUPERPOSE_COLOR_2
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

_FRAG_SHADER = """
#version 330 core
in vec3 v_color;
in float v_eye_z;

uniform float u_z_front;
uniform float u_z_back;

out vec4 frag_color;

void main() {
    if (v_eye_z > u_z_front || v_eye_z < u_z_back) {
        discard;
    }
    float span = max(0.0001, u_z_front - u_z_back);
    float depth_cue = clamp((v_eye_z - u_z_back) / span, 0.0, 1.0);
    frag_color = vec4(v_color * depth_cue, 1.0);
}
"""


class MolCanvasWidget(QOpenGLWidget):
    """Hardware-accelerated 3D protein line viewer with depth-cue, pivot, lasso, and picking."""

    atomColorClicked = Signal(str, int)         # (structure_id, residue_idx)
    atomDisplayClicked = Signal(str, int)       # (structure_id, residue_idx)
    atomSuperposeClicked = Signal(str, int, int)  # (structure_id, residue_idx, atom_idx)
    selectionChanged = Signal()
    statusMessage = Signal(str)

    def __init__(self, project: ProjectState, parent=None) -> None:
        super().__init__(parent)
        self.project = project
        self.camera = Camera()

        self.ctx: moderngl.Context | None = None
        self.prog: moderngl.Program | None = None
        self.vbo: moderngl.Buffer | None = None
        self.vao: moderngl.VertexArray | None = None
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
        self._lasso_points: list[QPointF] = []
        self._is_lassoing: bool = False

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
        self.update()

    def fit_view(self) -> None:
        pts_list = [st.world_coords() for st in self.project.structures if st.visible and len(st.world_coords()) > 0]
        if pts_list:
            self.camera.fit_points(np.vstack(pts_list))
        else:
            self.camera.fit_points(np.zeros((0, 3), dtype=np.float64))
        self.update()

    def reset_pivot_to_center_of_mass(self) -> None:
        self.camera.pivot = self.project.center_of_visible_structures()
        self.statusMessage.emit("Pivot reset to center of mass of visible structures")
        self.update()

    # ------------------------------------------------------------------
    # OpenGL Lifecycle
    # ------------------------------------------------------------------

    def initializeGL(self) -> None:
        self.ctx = moderngl.create_context()
        self.prog = self.ctx.program(vertex_shader=_VERT_SHADER, fragment_shader=_FRAG_SHADER)
        self._geometry_dirty = True

    def _rebuild_buffers(self) -> None:
        if self.ctx is None or self.prog is None:
            return

        valid_ids = {st.id for st in self.project.structures}
        for stale_id in [k for k in self._struct_vbo_cache if k not in valid_ids]:
            del self._struct_vbo_cache[stale_id]

        in_sup = self.project.mode == InteractionMode.SUPERPOSE
        rebuild_all = in_sup or (self._dirty_struct_ids is None)
        dirty_ids = self._dirty_struct_ids

        chunks: list[np.ndarray] = []
        for st in self.project.structures:
            if not st.visible:
                self._struct_vbo_cache.pop(st.id, None)
                continue
            if rebuild_all or (dirty_ids is not None and st.id in dirty_ids) or (st.id not in self._struct_vbo_cache):
                override_rgb: RGB | None = None
                if in_sup:
                    if st.id == self.project.superpose.struct1_id:
                        override_rgb = SUPERPOSE_COLOR_1
                    elif st.id == self.project.superpose.struct2_id:
                        override_rgb = SUPERPOSE_COLOR_2
                self._struct_vbo_cache[st.id] = build_structure_line_vertices(st, override_rgb)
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

    def paintGL(self) -> None:
        if self.ctx is None or self.prog is None:
            return

        if self._geometry_dirty:
            self._rebuild_buffers()

        painter = QPainter(self)
        painter.beginNativePainting()

        fbo = self.ctx.detect_framebuffer()
        fbo.use()
        dpr = self.devicePixelRatioF()
        w_phys = max(1, int(round(self.width() * dpr)))
        h_phys = max(1, int(round(self.height() * dpr)))
        fbo.viewport = (0, 0, w_phys, h_phys)

        self.ctx.clear(0.0, 0.0, 0.0, 1.0)
        self.ctx.enable(moderngl.DEPTH_TEST)

        if self.vao is not None and self._vertex_count > 0:
            aspect = max(1e-4, self.width() / float(max(1, self.height())))
            view = self.camera.view_matrix().astype(np.float32)
            proj = self.camera.projection_matrix(aspect).astype(np.float32)
            # ModernGL expects column-major bytes; transpose numpy row-major matrices
            self.prog["u_view"].write(view.T.tobytes())
            self.prog["u_proj"].write(proj.T.tobytes())
            self.prog["u_z_front"].value = float(self.camera.z_front)
            self.prog["u_z_back"].value = float(self.camera.z_back)
            self.vao.render(moderngl.LINES)

        painter.endNativePainting()

        self._draw_overlay(painter)
        painter.end()

    def _draw_overlay(self, painter: QPainter) -> None:
        painter.setRenderHint(QPainter.Antialiasing, True)

        # Lasso polygon
        if self._is_lassoing and len(self._lasso_points) >= 2:
            poly_path = QPainterPath()
            poly_path.moveTo(self._lasso_points[0])
            for pt in self._lasso_points[1:]:
                poly_path.lineTo(pt)
            # Subtle translucent fill + solid bright trail + dashed closing line
            closed_path = QPainterPath(poly_path)
            closed_path.closeSubpath()
            painter.setPen(Qt.NoPen)
            painter.setBrush(QColor(0, 225, 225, 36))
            painter.drawPath(closed_path)

            painter.setBrush(Qt.NoBrush)
            painter.setPen(QPen(QColor(0, 245, 245, 240), 2.0, Qt.SolidLine))
            painter.drawPath(poly_path)

            painter.setPen(QPen(QColor(0, 245, 245, 160), 1.4, Qt.DashLine))
            painter.drawLine(self._lasso_points[-1], self._lasso_points[0])

        # Compact HUD badge in top-left corner
        mode = self.project.mode
        badge_text = self._hud_text()
        if badge_text:
            font = QFont("Segoe UI", 9)
            font.setBold(True)
            painter.setFont(font)
            fm = painter.fontMetrics()
            rect_w = fm.horizontalAdvance(badge_text) + 22
            rect_h = fm.height() + 10
            if mode == InteractionMode.COLOR and self.project.active_color is not None:
                rect_w += 18
            painter.setPen(QPen(QColor(70, 80, 95), 1))
            painter.setBrush(QColor(18, 22, 28, 210))
            painter.drawRoundedRect(10, 10, rect_w, rect_h, 6, 6)

            text_x = 20
            if mode == InteractionMode.COLOR:
                swatch = QColor(*self.project.active_color) if self.project.active_color else QColor(220, 220, 220)
                painter.setBrush(swatch)
                painter.setPen(QPen(QColor(255, 255, 255), 1))
                painter.drawRect(18, 15, 12, 12)
                text_x = 36

            painter.setPen(QColor(235, 240, 248))
            painter.drawText(text_x, 10 + fm.ascent() + 5, badge_text)

    def _hud_text(self) -> str:
        mode = self.project.mode
        if mode == InteractionMode.NAVIGATE:
            n_sel = len(self.project.selected_residues)
            return f"Mode: Navigate (RMB rotate | LMB lasso | MMB click pivot / drag pan){f'  |  Selected: {n_sel}' if n_sel else ''}"
        if mode == InteractionMode.COLOR:
            col_desc = "Element [0]" if self.project.active_color is None else f"RGB{self.project.active_color}"
            return f"Mode: Color [c] — {col_desc} (LMB click atom/seq | 1-9, 0 | Esc exit)"
        if mode == InteractionMode.DISPLAY:
            return f"Mode: Display [d] — {self.project.active_display_aspect} (LMB click atom | Esc exit)"
        if mode == InteractionMode.HIDE:
            return f"Mode: Hide [h] — {self.project.active_display_aspect} (LMB click atom | Esc exit)"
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

    # ------------------------------------------------------------------
    # Mouse & Wheel Events
    # ------------------------------------------------------------------

    def mousePressEvent(self, event: QMouseEvent) -> None:
        self._last_pos = event.position()
        self._press_pos = event.position()
        btn = event.button()
        if btn == Qt.MiddleButton:
            self._mmb_moved = False
        elif btn == Qt.LeftButton:
            self._lmb_moved = False
            mode = self.project.mode
            if mode == InteractionMode.NAVIGATE:
                self._is_lassoing = True
                self._lasso_points = [event.position()]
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
        both_mid_right = bool(buttons & Qt.MiddleButton) and bool(buttons & Qt.RightButton)

        if both_mid_right:
            self._mmb_moved = True
            self.camera.zoom_factor(math.exp(-dy * 0.01))
            self.update()
            return

        if buttons & Qt.RightButton:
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
            dist = math.hypot(pos.x() - self._press_pos.x(), pos.y() - self._press_pos.y())
            if dist >= 4.0:
                self._lmb_moved = True
            if self._is_lassoing and self.project.mode == InteractionMode.NAVIGATE:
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

        if btn == Qt.MiddleButton and not self._mmb_moved:
            hit = self._pick_nearest_atom(pos)
            if hit is not None:
                sid, r_idx, a_idx = hit
                st = self.project.structure_by_id(sid)
                if st is not None:
                    world = st.world_coords()
                    self.camera.pivot = world[a_idx].copy()
                    self.statusMessage.emit(f"Pivot set to {st.name}:{st.residue_label(r_idx)} {st.atoms[a_idx].name}")
                    self.update()
            event.accept()
            return

        if btn == Qt.LeftButton:
            additive = bool(event.modifiers() & Qt.ShiftModifier)
            mode = self.project.mode
            if mode == InteractionMode.NAVIGATE:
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
                self._is_lassoing = False
                self._lasso_points.clear()
                self.mark_geometry_dirty(structure_ids=set())
            event.accept()
            return

    def wheelEvent(self, event: QWheelEvent) -> None:
        delta = event.angleDelta().y()
        if delta == 0:
            delta = event.pixelDelta().y()
        if delta == 0:
            return
        steps = delta / 120.0
        if event.modifiers() & Qt.ShiftModifier:
            self.camera.zoom_factor(0.90 ** steps)
        else:
            # Wheel adjusts Depth Cue / Slab
            self.camera.adjust_slab(1.10 ** (-steps))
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
            self.doneCurrent()
        super().closeEvent(event)
