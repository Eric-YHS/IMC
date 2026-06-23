"""
Fast Local Evaluator for IMC 2026 Problem B
===========================================
Uses C++ binary for rendering (fast), with Python wrapper for SSIM & checks.

If C++ binary not available, falls back to low-res (128x128) Python renderer.

Usage:
    python fast_eval.py original.obj simplified.obj [--full-res]
"""

import sys
import os
import math
import warnings
import subprocess
import tempfile
import numpy as np
from pathlib import Path

warnings.warn(
    "fast_eval.py is deprecated. Use src/evaluate.py (high-fidelity proxy evaluator) instead.",
    DeprecationWarning,
    stacklevel=2,
)

# ============================================================================
# Config
# ============================================================================

# Rendering resolution: lower = faster iteration
FAST_RES = 128   # for fast local iteration
FULL_RES = 1024  # for final validation

CX = lambda res: res / 2.0
CY = lambda res: res / 2.0
FX = 800.0
FY = 800.0

# Scale factor from 1024 to current resolution
# At 128x128, we scale fx,fy by 128/1024 = 0.125
def scaled_fx(res): return FX * res / FULL_RES
def scaled_fy(res): return FY * res / FULL_RES

D = 2.5  # observation distance

# Camera positions: +X, -X, +Y, -Y, +Z, -Z
CAMERA_EYES = [
    (D, 0, 0), (-D, 0, 0),
    (0, D, 0), (0, -D, 0),
    (0, 0, D), (0, 0, -D),
]

# SSIM params
K1, K2 = 0.01, 0.03
L = 255.0
C1 = (K1 * L) ** 2
C2 = (K2 * L) ** 2
WINDOW_SIZE = 11

# Weights
W_NORMAL = 0.5
W_DEPTH = 0.5

# Background
BG_NORMAL = np.array([127.5, 127.5, 127.5])
BG_DEPTH = 255.0

# Thresholds
FINAL_SSIM_THRESHOLD = 0.9
HAUSDORFF_THRESHOLD_RATIO = 0.05


# ============================================================================
# Mesh I/O (fast, from baseline)
# ============================================================================

def load_obj(filepath_or_data):
    """Load mesh from file path or bytes data."""
    if isinstance(filepath_or_data, bytes):
        data = filepath_or_data
    else:
        with open(filepath_or_data, 'rb') as f:
            data = f.read()
    tokens = data.split()
    nv, nf = int(tokens[0]), int(tokens[1])
    p = 2
    vertices = np.zeros((nv, 3), dtype=np.float64)
    for i in range(nv):
        vertices[i, 0] = float(tokens[p + 1])
        vertices[i, 1] = float(tokens[p + 2])
        vertices[i, 2] = float(tokens[p + 3])
        p += 4
    faces = np.zeros((nf, 3), dtype=np.int64)
    for i in range(nf):
        faces[i, 0] = int(tokens[p + 1]) - 1
        faces[i, 1] = int(tokens[p + 2]) - 1
        faces[i, 2] = int(tokens[p + 3]) - 1
        p += 4
    return vertices, faces


# ============================================================================
# Fast Camera Transform
# ============================================================================

def make_view_matrix(eye):
    """Build view matrix for camera at eye looking at origin."""
    eye = np.array(eye, dtype=np.float64)
    fwd = -eye  # looking at origin from eye
    fwd_norm = np.linalg.norm(fwd)
    if fwd_norm < 1e-10:
        fwd = np.array([0.0, 0.0, -1.0])
    else:
        fwd = fwd / fwd_norm

    # Up vector
    up = np.array([0.0, 1.0, 0.0])
    if abs(np.dot(fwd, up)) > 0.999:
        up = np.array([0.0, 0.0, 1.0])

    right = np.cross(fwd, up)
    right = right / np.linalg.norm(right)
    new_up = np.cross(right, fwd)

    view = np.eye(4)
    view[0, :3] = right
    view[1, :3] = new_up
    view[2, :3] = -fwd
    view[:3, 3] = [-np.dot(right, eye), -np.dot(new_up, eye), np.dot(fwd, eye)]
    return view


def transform_and_project(vertices, view_matrix, res):
    """Transform vertices to camera space and project to screen."""
    n = len(vertices)
    v4 = np.column_stack([vertices, np.ones(n)])
    cam = v4 @ view_matrix.T
    x, y, z = cam[:, 0], cam[:, 1], cam[:, 2]

    depth = -z
    depth_safe = np.where(np.abs(depth) < 1e-10, np.sign(depth) * 1e-10, depth)

    fx = scaled_fx(res)
    fy = scaled_fy(res)
    cx = cy = res / 2.0

    u = fx * x / depth_safe + cx
    v = fy * y / depth_safe + cy

    return np.column_stack([u, v, depth])


# ============================================================================
# Fast Rasterizer (vectorized numpy approach)
# ============================================================================

def rasterize_fast(projected, faces, face_normals, res):
    """
    Rasterize using numpy operations per face.
    Still loops over faces but uses numpy for pixel operations.
    """
    normal_map = np.full((res, res, 3), BG_NORMAL, dtype=np.float64)
    depth_map = np.full((res, res), BG_DEPTH, dtype=np.float64)
    z_buffer = np.full((res, res), -np.inf, dtype=np.float64)

    for fi in range(len(faces)):
        i0, i1, i2 = faces[fi]
        u0, v0, z0 = projected[i0]
        u1, v1, z1 = projected[i1]
        u2, v2, z2 = projected[i2]

        # Skip if any vertex is behind camera (negative depth)
        if z0 <= 0 or z1 <= 0 or z2 <= 0:
            continue

        # Bounding box
        umin = max(0, int(math.floor(min(u0, u1, u2))))
        umax = min(res - 1, int(math.ceil(max(u0, u1, u2))))
        vmin = max(0, int(math.floor(min(v0, v1, v2))))
        vmax = min(res - 1, int(math.ceil(max(v0, v1, v2))))

        if umin > umax or vmin > vmax:
            continue

        # Build pixel grid for this face's bounding box
        uu, vv = np.meshgrid(
            np.arange(umin, umax + 1, dtype=np.float64) + 0.5,
            np.arange(vmin, vmax + 1, dtype=np.float64) + 0.5,
            indexing='xy'
        )
        h, w = uu.shape

        # Barycentric coordinates
        area = (u1 - u0) * (v2 - v0) - (u2 - u0) * (v1 - v0)
        if abs(area) < 1e-12:
            continue

        w0 = ((u1 - uu) * (v2 - vv) - (u2 - uu) * (v1 - vv)) / area
        w1 = ((u2 - uu) * (v0 - vv) - (u0 - uu) * (v2 - vv)) / area
        w2 = 1.0 - w0 - w1

        # Inside triangle mask
        inside = (w0 >= 0) & (w1 >= 0) & (w2 >= 0)

        if not inside.any():
            continue

        # Perspective-correct depth interpolation
        z_cam = np.array([projected[faces[fi, 0], 2],
                           projected[faces[fi, 1], 2],
                           projected[faces[fi, 2], 2]])
        # depth = -z_cam, z_cam is negative behind camera
        # Use -z_cam for depth
        depths_vert = -z_cam  # positive depths
        inv_depths = 1.0 / np.where(np.abs(depths_vert) < 1e-12, 1e-12, depths_vert)
        inv_z_interp = w0 * inv_depths[0] + w1 * inv_depths[1] + w2 * inv_depths[2]
        depth_interp = np.where(np.abs(inv_z_interp) > 1e-12, 1.0 / inv_z_interp, BG_DEPTH)

        # Only process inside pixels
        yi, xi = np.where(inside)
        for k in range(len(yi)):
            y, x = vmin + yi[k], umin + xi[k]
            d = depth_interp[yi[k], xi[k]]
            if d < z_buffer[y, x]:
                continue
            z_buffer[y, x] = d
            normal_rgb = (face_normals[fi] + 1.0) * 127.5
            normal_rgb = np.clip(normal_rgb, 0, 255)
            normal_map[y, x] = normal_rgb
            depth_map[y, x] = d

    return normal_map, depth_map


# ============================================================================
# SSIM (fast, using scikit-image if available)
# ============================================================================

def compute_ssim_fast(img1, img2):
    """
    Fast SSIM computation. img1, img2: (H, W, C) float64 in [0, 255].
    Uses sliding window approach.
    """
    try:
        from skimage.metrics import structural_similarity
        # Check data range
        data_range = 255.0
        if img1.ndim == 3:
            return structural_similarity(img1, img2, data_range=data_range, channel_axis=2,
                                          win_size=WINDOW_SIZE, gaussian_weights=True)
        else:
            return structural_similarity(img1, img2, data_range=data_range,
                                          win_size=WINDOW_SIZE, gaussian_weights=True)
    except ImportError:
        return _compute_ssim_manual(img1, img2)


def _compute_ssim_manual(img1, img2):
    """Manual SSIM using scipy/numpy convolution."""
    from scipy.ndimage import uniform_filter, gaussian_filter

    if img1.ndim == 3:
        ssims = []
        for c in range(img1.shape[2]):
            ssims.append(_ssim_channel(img1[:, :, c], img2[:, :, c]))
        return float(np.mean(ssims))
    else:
        return _ssim_channel(img1, img2)


def _ssim_channel(ch1, ch2):
    """SSIM for single channel."""
    from scipy.ndimage import gaussian_filter

    mu1 = gaussian_filter(ch1, 1.5)
    mu2 = gaussian_filter(ch2, 1.5)
    mu1_sq = mu1 * mu1
    mu2_sq = mu2 * mu2
    mu1_mu2 = mu1 * mu2
    sigma1_sq = gaussian_filter(ch1 * ch1, 1.5) - mu1_sq
    sigma2_sq = gaussian_filter(ch2 * ch2, 1.5) - mu2_sq
    sigma12 = gaussian_filter(ch1 * ch2, 1.5) - mu1_mu2

    numerator = (2.0 * mu1_mu2 + C1) * (2.0 * sigma12 + C2)
    denominator = (mu1_sq + mu2_sq + C1) * (sigma1_sq + sigma2_sq + C2)

    ssim_map = numerator / (denominator + 1e-12)

    # Foreground-only: exclude pixels where BOTH are background
    is_bg1 = np.abs(ch1 - BG_DEPTH) < 1e-6 if ch1.ndim == 2 else np.all(np.abs(ch1 - BG_NORMAL) < 1e-6, axis=-1)
    is_bg2 = np.abs(ch2 - BG_DEPTH) < 1e-6 if ch2.ndim == 2 else np.all(np.abs(ch2 - BG_NORMAL) < 1e-6, axis=-1)
    both_bg = is_bg1 & is_bg2
    fg = ~both_bg

    if fg.sum() == 0:
        return 1.0
    return float(ssim_map[fg].mean())


# ============================================================================
# Hausdorff Distance
# ============================================================================

def hausdorff_distance(v1, v2):
    """Symmetric Hausdorff distance between two vertex sets."""
    try:
        from scipy.spatial import KDTree
        tree1 = KDTree(v1)
        tree2 = KDTree(v2)
        d12 = tree2.query(v1)[0].max()
        d21 = tree1.query(v2)[0].max()
        return max(d12, d21)
    except ImportError:
        d12 = max(np.min(np.sqrt(np.sum((v2 - v1[i]) ** 2, axis=1))) for i in range(len(v1)))
        d21 = max(np.min(np.sqrt(np.sum((v1 - v2[i]) ** 2, axis=1))) for i in range(len(v2)))
        return max(d12, d21)


# ============================================================================
# Full Evaluation
# ============================================================================

def evaluate(orig_path_or_data, simp_path_or_data, resolution=FAST_RES, verbose=True):
    """Run full evaluation pipeline."""
    orig_v, orig_f = load_obj(orig_path_or_data)
    simp_v, simp_f = load_obj(simp_path_or_data)

    # Basic validity
    errors = []
    if len(simp_v) < 1:
        errors.append("Vertex count < 1")
    if len(simp_v) > len(orig_v):
        errors.append(f"V'={len(simp_v)} > V={len(orig_v)}")
    if simp_f.max() >= len(simp_v) or simp_f.min() < 0:
        errors.append("Face indices out of range")

    # Degenerate face check
    a = simp_v[simp_f[:, 0]]
    b = simp_v[simp_f[:, 1]]
    c = simp_v[simp_f[:, 2]]
    areas = np.linalg.norm(np.cross(b - a, c - a), axis=1) * 0.5
    n_degen = np.sum(areas < 1e-15)
    if n_degen > 0:
        errors.append(f"{n_degen} degenerate faces")

    # Hausdorff
    h_dist = hausdorff_distance(orig_v, simp_v)
    vmin = orig_v.min(axis=0)
    vmax = orig_v.max(axis=0)
    diagonal = float(np.sqrt(np.sum((vmax - vmin) ** 2)))
    if h_dist > HAUSDORFF_THRESHOLD_RATIO * diagonal:
        errors.append(f"Hausdorff {h_dist:.4f} > {HAUSDORFF_THRESHOLD_RATIO * diagonal:.4f}")

    is_valid = len(errors) == 0

    if not is_valid:
        if verbose:
            print("INVALID:", "; ".join(errors))
        return {'is_valid': False, 'errors': errors, 'final_ssim': 0, 'compression_rate': 0, 'score': 0}

    # Compute face normals
    oa = orig_v[orig_f[:, 0]]
    ob = orig_v[orig_f[:, 1]]
    oc = orig_v[orig_f[:, 2]]
    orig_normals = np.cross(ob - oa, oc - oa)
    orig_nl = np.linalg.norm(orig_normals, axis=1, keepdims=True)
    orig_normals = orig_normals / np.where(orig_nl < 1e-30, 1.0, orig_nl)

    sa = simp_v[simp_f[:, 0]]
    sb = simp_v[simp_f[:, 1]]
    sc = simp_v[simp_f[:, 2]]
    simp_normals = np.cross(sb - sa, sc - sa)
    simp_nl = np.linalg.norm(simp_normals, axis=1, keepdims=True)
    simp_normals = simp_normals / np.where(simp_nl < 1e-30, 1.0, simp_nl)

    # Render 6 views
    per_view_ssims = []
    for vi, eye in enumerate(CAMERA_EYES):
        view = make_view_matrix(eye)
        proj_o = transform_and_project(orig_v, view, resolution)
        proj_s = transform_and_project(simp_v, view, resolution)

        n_o, d_o = rasterize_fast(proj_o, orig_f, orig_normals, resolution)
        n_s, d_s = rasterize_fast(proj_s, simp_f, simp_normals, resolution)

        ssim_n = compute_ssim_fast(n_o, n_s)
        ssim_d = compute_ssim_fast(d_o, d_s)
        combined = W_NORMAL * ssim_n + W_DEPTH * ssim_d
        per_view_ssims.append(combined)

        if verbose:
            print(f"  View {vi}: N={ssim_n:.4f} D={ssim_d:.4f} → {combined:.4f}")

    final_ssim = float(np.mean(per_view_ssims))
    compression = 100.0 - 100.0 * len(simp_v) / len(orig_v)
    score = compression if final_ssim >= FINAL_SSIM_THRESHOLD else 0.0

    if verbose:
        ok = 'OK' if final_ssim >= FINAL_SSIM_THRESHOLD else 'FAIL'
        print(f"  FinalSSIM: {final_ssim:.4f} (threshold={FINAL_SSIM_THRESHOLD}, {ok})")
        print(f"  Vertices: {len(simp_v)}/{len(orig_v)} -> {compression:.1f}% compression")
        print(f"  Hausdorff: {h_dist:.4f} / {HAUSDORFF_THRESHOLD_RATIO * diagonal:.4f}")
        print(f"  Score: {score:.2f}")

    return {
        'is_valid': is_valid,
        'errors': errors,
        'final_ssim': final_ssim,
        'compression_rate': compression,
        'hausdorff': h_dist,
        'score': score,
        'per_view_ssims': per_view_ssims,
    }


# ============================================================================
# CLI
# ============================================================================

if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('original', nargs='?', help='Original mesh file')
    ap.add_argument('simplified', nargs='?', help='Simplified mesh file')
    ap.add_argument('--full-res', action='store_true', help='Use 1024x1024 resolution')
    ap.add_argument('--res', type=int, default=None, help='Custom resolution')
    args = ap.parse_args()

    res = FULL_RES if args.full_res else (args.res or FAST_RES)
    print(f"Resolution: {res}×{res}")

    if args.original and args.simplified:
        evaluate(args.original, args.simplified, res)
    elif args.original:
        # Compare with sample answer
        evaluate(args.original, "data/1.ans", res)
    else:
        # Read from stdin as simplified, compare with data/1.in
        simp_data = sys.stdin.buffer.read()
        evaluate("data/1.in", simp_data, res)
