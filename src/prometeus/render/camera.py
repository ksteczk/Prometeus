"""3D camera, slab/depth-cue math, screen projection, and lasso polygon testing."""

from __future__ import annotations

import math

import numpy as np


def _rot_x(angle: float) -> np.ndarray:
    c, s = math.cos(angle), math.sin(angle)
    return np.array([[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]], dtype=np.float64)


def _rot_y(angle: float) -> np.ndarray:
    c, s = math.cos(angle), math.sin(angle)
    return np.array([[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]], dtype=np.float64)


def _orthonormalize(rot: np.ndarray) -> np.ndarray:
    u, _s, vt = np.linalg.svd(rot)
    r = u @ vt
    if np.linalg.det(r) < 0:
        u[:, -1] *= -1.0
        r = u @ vt
    return r


class Camera:
    """Pivot-centered 3D camera with synchronized GLSL/CPU slab & linear depth cue."""

    def __init__(self) -> None:
        self.pivot: np.ndarray = np.zeros(3, dtype=np.float64)
        self.rotation: np.ndarray = np.eye(3, dtype=np.float64)
        self.distance: float = 60.0
        self.fov_deg: float = 40.0
        self.slab_half: float = 35.0
        self.slab_offset: float = 0.0
        self.orthographic: bool = True
        self.near_plane: float = 0.5
        self.far_plane: float = 2000.0

    def to_dict(self) -> dict:
        return {
            "pivot": self.pivot.tolist(),
            "rotation": self.rotation.tolist(),
            "distance": float(self.distance),
            "fov_deg": float(self.fov_deg),
            "slab_half": float(self.slab_half),
            "slab_offset": float(self.slab_offset),
            "orthographic": bool(self.orthographic),
        }

    def from_dict(self, data: dict) -> None:
        if "pivot" in data:
            self.pivot = np.asarray(data["pivot"], dtype=np.float64).reshape(3)
        if "rotation" in data:
            self.rotation = _orthonormalize(np.asarray(data["rotation"], dtype=np.float64).reshape(3, 3))
        if "distance" in data:
            self.distance = max(2.0, float(data["distance"]))
        if "fov_deg" in data:
            self.fov_deg = float(data["fov_deg"])
        if "slab_half" in data:
            self.slab_half = max(2.0, float(data["slab_half"]))
        if "slab_offset" in data:
            self.slab_offset = float(data["slab_offset"])
        if "orthographic" in data:
            self.orthographic = bool(data["orthographic"])

    def view_matrix(self) -> np.ndarray:
        """4x4 view matrix V where p_eye = V @ [p_world, 1]."""
        v = np.eye(4, dtype=np.float64)
        v[:3, :3] = self.rotation
        v[:3, 3] = -self.rotation @ self.pivot + np.array([0.0, 0.0, -self.distance], dtype=np.float64)
        return v

    def projection_matrix(self, aspect: float) -> np.ndarray:
        """4x4 perspective or orthographic projection matrix P (OpenGL NDC z in [-1, 1])."""
        aspect = max(1e-4, float(aspect))
        p = np.zeros((4, 4), dtype=np.float64)
        if self.orthographic:
            half_h = max(0.5, self.distance * math.tan(math.radians(self.fov_deg) * 0.5))
            half_w = max(0.5, half_h * aspect)
            z_far = max(500.0, self.distance + abs(self.slab_offset) + self.slab_half * 2.0 + 200.0)
            z_near = -z_far
            p[0, 0] = 1.0 / half_w
            p[1, 1] = 1.0 / half_h
            p[2, 2] = -2.0 / (z_far - z_near)
            p[2, 3] = -(z_far + z_near) / (z_far - z_near)
            p[3, 3] = 1.0
            return p

        f = 1.0 / math.tan(math.radians(self.fov_deg) * 0.5)
        z_near = self.near_plane
        z_far = max(z_near + 10.0, self.distance + abs(self.slab_offset) + max(self.slab_half * 2.0, 500.0))
        p[0, 0] = f / aspect
        p[1, 1] = f
        p[2, 2] = (z_far + z_near) / (z_near - z_far)
        p[2, 3] = (2.0 * z_far * z_near) / (z_near - z_far)
        p[3, 2] = -1.0
        return p

    def rotate_drag(self, dx: float, dy: float, sensitivity: float = 0.0065) -> None:
        d_rot = _rot_x(dy * sensitivity) @ _rot_y(dx * sensitivity)
        self.rotation = _orthonormalize(d_rot @ self.rotation)

    def pan_drag(self, dx: float, dy: float, viewport_h: int) -> None:
        vh = max(1.0, float(viewport_h))
        world_height = 2.0 * self.distance * math.tan(math.radians(self.fov_deg) * 0.5)
        scale = world_height / vh
        delta_eye = np.array([-dx * scale, dy * scale, 0.0], dtype=np.float64)
        self.pivot = self.pivot + self.rotation.T @ delta_eye

    def zoom_factor(self, factor: float) -> None:
        self.distance = float(np.clip(self.distance * factor, 3.0, 1000.0))

    def adjust_slab(self, factor: float) -> None:
        self.slab_half = float(np.clip(self.slab_half * factor, 2.0, 500.0))

    def shift_slab(self, delta: float) -> None:
        limit = max(200.0, self.distance * 1.5)
        self.slab_offset = float(np.clip(self.slab_offset + delta, -limit, limit))

    def fit_points(self, world_pts: np.ndarray) -> None:
        self.slab_offset = 0.0
        if len(world_pts) == 0:
            self.pivot = np.zeros(3, dtype=np.float64)
            self.distance = 60.0
            self.slab_half = 35.0
            return
        center = world_pts.mean(axis=0)
        radii = np.linalg.norm(world_pts - center, axis=1)
        radius = float(np.max(radii)) if len(radii) > 0 else 20.0
        radius = max(8.0, radius)
        self.pivot = center
        self.distance = radius / math.tan(math.radians(self.fov_deg) * 0.5) * 1.15
        self.slab_half = radius * 1.15

    @property
    def z_front(self) -> float:
        return -self.distance + self.slab_offset + self.slab_half

    @property
    def z_back(self) -> float:
        return -self.distance + self.slab_offset - self.slab_half

    def depth_cue_factors(self, world_pts: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Compute exact depth-cue brightness [0..1] and slab membership for world points."""
        if len(world_pts) == 0:
            return np.zeros((0,), dtype=np.float64), np.zeros((0,), dtype=bool)
        rel = world_pts - self.pivot
        z_eye = (rel @ self.rotation[2, :]) - self.distance
        zf = self.z_front
        zb = self.z_back
        span = max(1e-4, zf - zb)
        t = np.clip((z_eye - zb) / span, 0.0, 1.0)
        inside_slab = (z_eye >= zb) & (z_eye <= zf)
        if not self.orthographic:
            inside_slab &= z_eye <= -self.near_plane
        return t, inside_slab

    def project_points(
        self,
        world_pts: np.ndarray,
        width: int,
        height: int,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Project world points (N, 3) to logical screen coords (N, 2), depth_cue (N,), inside_slab (N,)."""
        n = len(world_pts)
        if n == 0 or width <= 0 or height <= 0:
            return (
                np.zeros((0, 2), dtype=np.float64),
                np.zeros((0,), dtype=np.float64),
                np.zeros((0,), dtype=bool),
            )
        aspect = width / float(height)
        vp = self.projection_matrix(aspect) @ self.view_matrix()
        ones = np.ones((n, 1), dtype=np.float64)
        hom = np.hstack([world_pts, ones])  # (N, 4)
        clip = hom @ vp.T
        w = clip[:, 3]
        valid_w = w > 1e-6
        w_safe = np.where(valid_w, w, 1.0)
        ndc = clip[:, :3] / w_safe[:, None]
        sx = (ndc[:, 0] * 0.5 + 0.5) * width
        sy = (1.0 - (ndc[:, 1] * 0.5 + 0.5)) * height
        depth_t, inside_slab = self.depth_cue_factors(world_pts)
        valid = inside_slab & valid_w
        return np.column_stack([sx, sy]), depth_t, valid


def points_in_polygon(pts_2d: np.ndarray, poly_2d: np.ndarray) -> np.ndarray:
    """Vectorized ray-casting point-in-polygon test for Nx2 points and Mx2 polygon."""
    n = len(pts_2d)
    if n == 0 or len(poly_2d) < 3:
        return np.zeros((n,), dtype=bool)

    px = pts_2d[:, 0]
    py = pts_2d[:, 1]
    inside = np.zeros((n,), dtype=bool)
    m = len(poly_2d)
    j = m - 1
    for i in range(m):
        xi, yi = float(poly_2d[i, 0]), float(poly_2d[i, 1])
        xj, yj = float(poly_2d[j, 0]), float(poly_2d[j, 1])
        denom = (yj - yi)
        if abs(denom) > 1e-12:
            cond = ((yi > py) != (yj > py)) & (px < (xj - xi) * (py - yi) / denom + xi)
            inside ^= cond
        j = i
    return inside
