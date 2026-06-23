"""Faithful software rasterizer for the IMC 2026 virtual photography evaluator."""

from __future__ import annotations

import math
from typing import List, Tuple
import numpy as np


# ---------------------------------------------------------------------------
# Official camera parameters
# ---------------------------------------------------------------------------

D = 2.5
FX = 800.0
FY = 800.0

CAMERA_EYES = [
    (D, 0.0, 0.0),   # +X
    (-D, 0.0, 0.0),  # -X
    (0.0, D, 0.0),   # +Y
    (0.0, -D, 0.0),  # -Y
    (0.0, 0.0, D),   # +Z
    (0.0, 0.0, -D),  # -Z
]

BG_NORMAL = np.array([127.5, 127.5, 127.5], dtype=np.float64)
BG_DEPTH = 255.0


# ---------------------------------------------------------------------------
# Camera transforms
# ---------------------------------------------------------------------------

def _look_at_matrix(eye: Tuple[float, float, float]) -> np.ndarray:
    """Build a right-handed view matrix: world space -> camera space.

    Camera looks down -Z in camera space.
    """
    eye = np.array(eye, dtype=np.float64)
    fwd = -eye  # from eye towards origin
    fwd_norm = np.linalg.norm(fwd)
    if fwd_norm < 1e-12:
        fwd = np.array([0.0, 0.0, -1.0])
    else:
        fwd /= fwd_norm

    up = np.array([0.0, 1.0, 0.0], dtype=np.float64)
    if abs(np.dot(fwd, up)) > 0.999:
        up = np.array([0.0, 0.0, 1.0], dtype=np.float64)

    right = np.cross(fwd, up)
    right_norm = np.linalg.norm(right)
    if right_norm < 1e-12:
        right = np.array([1.0, 0.0, 0.0])
    else:
        right /= right_norm

    new_up = np.cross(right, fwd)

    view = np.eye(4, dtype=np.float64)
    view[0, :3] = right
    view[1, :3] = new_up
    view[2, :3] = -fwd
    view[:3, 3] = np.array([
        -np.dot(right, eye),
        -np.dot(new_up, eye),
        np.dot(fwd, eye),
    ])
    return view


def _transform_vertices(vertices: np.ndarray, view_matrix: np.ndarray) -> np.ndarray:
    """Transform vertices to camera space."""
    n = vertices.shape[0]
    v4 = np.column_stack([vertices, np.ones(n, dtype=np.float64)])
    cam = v4 @ view_matrix.T
    return cam[:, :3]


def _project_vertices(cam_vertices: np.ndarray, resolution: int) -> np.ndarray:
    """Perspective project camera-space vertices to screen coordinates.

    Returns (V, 3) array: (u, v, depth) where depth = -z_cam > 0.
    """
    x = cam_vertices[:, 0]
    y = cam_vertices[:, 1]
    z_cam = cam_vertices[:, 2]

    depth = -z_cam
    # Guard against division by zero / behind camera
    depth_safe = np.where(np.abs(depth) < 1e-12, np.sign(depth) * 1e-12, depth)
    depth_safe = np.where(depth_safe <= 0, 1e-12, depth_safe)

    scale = resolution / 1024.0
    fx = FX * scale
    fy = FY * scale
    cx = cy = resolution / 2.0

    u = fx * x / depth_safe + cx
    v = fy * y / depth_safe + cy
    return np.column_stack([u, v, depth_safe])


# ---------------------------------------------------------------------------
# Rasterizer
# ---------------------------------------------------------------------------

def _rasterize_view(projected: np.ndarray,
                    faces: np.ndarray,
                    face_normals: np.ndarray,
                    resolution: int) -> Tuple[np.ndarray, np.ndarray]:
    """Render one view to normal map and depth map.

    Parameters
    ----------
    projected : (V, 3) screen coords (u, v, depth) where depth > 0
    faces : (F, 3) int64 face indices
    face_normals : (F, 3) float64 normalized face normals
    resolution : int

    Returns
    -------
    normal_map : (H, W, 3) float64 in [0, 255]
    depth_map : (H, W) float64, background = 255.0
    """
    normal_map = np.full((resolution, resolution, 3), BG_NORMAL, dtype=np.float64)
    depth_map = np.full((resolution, resolution), BG_DEPTH, dtype=np.float64)
    z_buffer = np.full((resolution, resolution), -np.inf, dtype=np.float64)

    # Precompute normal RGB for each face
    normal_rgb = (face_normals + 1.0) * 127.5
    normal_rgb = np.clip(normal_rgb, 0.0, 255.0)

    for fi in range(faces.shape[0]):
        i0, i1, i2 = faces[fi]
        u0, v0, d0 = projected[i0]
        u1, v1, d1 = projected[i1]
        u2, v2, d2 = projected[i2]

        # Reject faces with any vertex behind the camera or degenerate projection
        if d0 <= 0 or d1 <= 0 or d2 <= 0:
            continue

        umin = max(0, int(math.floor(min(u0, u1, u2))))
        umax = min(resolution - 1, int(math.ceil(max(u0, u1, u2))))
        vmin = max(0, int(math.floor(min(v0, v1, v2))))
        vmax = min(resolution - 1, int(math.ceil(max(v0, v1, v2))))

        if umin > umax or vmin > vmax:
            continue

        # Edge equations denominator (twice signed area)
        area = (u1 - u0) * (v2 - v0) - (u2 - u0) * (v1 - v0)
        if abs(area) < 1e-12:
            continue

        # Pixel centers in the bounding box
        u_range = np.arange(umin, umax + 1, dtype=np.float64) + 0.5
        v_range = np.arange(vmin, vmax + 1, dtype=np.float64) + 0.5
        uu, vv = np.meshgrid(u_range, v_range, indexing="xy")

        # Barycentric coordinates at pixel centers
        w0 = ((u1 - uu) * (v2 - vv) - (u2 - uu) * (v1 - vv)) / area
        w1 = ((u2 - uu) * (v0 - vv) - (u0 - uu) * (v2 - vv)) / area
        w2 = 1.0 - w0 - w1

        inside = (w0 >= -1e-12) & (w1 >= -1e-12) & (w2 >= -1e-12)
        if not np.any(inside):
            continue

        # Perspective-correct depth interpolation:
        # 1 / depth_interp = w0 / d0 + w1 / d1 + w2 / d2
        inv_d0 = 1.0 / d0
        inv_d1 = 1.0 / d1
        inv_d2 = 1.0 / d2
        inv_depth = w0 * inv_d0 + w1 * inv_d1 + w2 * inv_d2
        depth_interp = np.where(np.abs(inv_depth) > 1e-12, 1.0 / inv_depth, BG_DEPTH)

        # Update z-buffer for inside pixels (vectorized per face)
        yi, xi = np.where(inside)
        if yi.size == 0:
            continue

        ys = vmin + yi
        xs = umin + xi
        ds = depth_interp[yi, xi]

        current_z = z_buffer[ys, xs]
        update = ds > current_z
        if not np.any(update):
            continue

        ys_u = ys[update]
        xs_u = xs[update]
        ds_u = ds[update]
        z_buffer[ys_u, xs_u] = ds_u
        depth_map[ys_u, xs_u] = ds_u
        normal_map[ys_u, xs_u] = normal_rgb[fi]

    return normal_map, depth_map


def render_views(vertices: np.ndarray,
                 faces: np.ndarray,
                 resolution: int = 1024) -> Tuple[List[np.ndarray], List[np.ndarray]]:
    """Render all 6 views.

    Returns
    -------
    normal_maps : list of 6 (H, W, 3) arrays
    depth_maps : list of 6 (H, W) arrays
    """
    # Compute face normals once
    a = vertices[faces[:, 0]]
    b = vertices[faces[:, 1]]
    c = vertices[faces[:, 2]]
    normals = np.cross(b - a, c - a)
    norms = np.linalg.norm(normals, axis=1, keepdims=True)
    normals = np.divide(normals, norms, out=normals, where=norms > 0.0)

    normal_maps = []
    depth_maps = []

    for eye in CAMERA_EYES:
        view = _look_at_matrix(eye)
        cam = _transform_vertices(vertices, view)
        projected = _project_vertices(cam, resolution)

        nmap, dmap = _rasterize_view(projected, faces, normals, resolution)
        normal_maps.append(nmap)
        depth_maps.append(dmap)

    return normal_maps, depth_maps
