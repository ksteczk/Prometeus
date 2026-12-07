"""Tests for 3D camera projection, slab/depth-cue math, and lasso polygon filtering."""

from __future__ import annotations

import numpy as np

from prometeus.render.camera import Camera, points_in_polygon


def test_depth_cue_and_slab_clipping() -> None:
    cam = Camera()
    cam.pivot = np.array([0.0, 0.0, 0.0], dtype=np.float64)
    cam.rotation = np.eye(3, dtype=np.float64)
    cam.distance = 50.0
    cam.slab_half = 10.0  # z_eye in [-60, -40]

    pts = np.array(
        [
            [0.0, 0.0, 10.0],    # z_eye = -40 (front edge) -> depth 1.0, inside
            [0.0, 0.0, 0.0],     # z_eye = -50 (pivot)      -> depth 0.5, inside
            [0.0, 0.0, -9.0],    # z_eye = -59 (near back)  -> depth 0.05, inside but < 0.20 threshold
            [0.0, 0.0, -25.0],   # z_eye = -75 (behind slab)-> outside slab
        ],
        dtype=np.float64,
    )

    depth_t, inside = cam.depth_cue_factors(pts)
    assert np.allclose(depth_t[:3], [1.0, 0.5, 0.05], atol=1e-6)
    assert list(inside) == [True, True, True, False]

    # Lasso visibility threshold (0.20) must exclude the dimmed (-9) and clipped (-25) atoms
    pts_2d, proj_t, valid = cam.project_points(pts, 800, 600)
    poly = np.array([[300, 200], [500, 200], [500, 400], [300, 400]], dtype=np.float64)
    in_poly = points_in_polygon(pts_2d, poly)
    selected = valid & (proj_t >= 0.20) & in_poly
    assert list(selected) == [True, True, False, False]
