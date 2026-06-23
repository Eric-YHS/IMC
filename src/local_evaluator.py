"""
Local Evaluator for IMC 2026 Problem B
======================================
Implements the full evaluation pipeline locally:
1. Mesh I/O (OBJ format)
2. Software rasterizer (6 views, 1024x1024)
3. Normal map & depth map generation
4. SSIM computation (11x11 window)
5. Hausdorff distance
6. Mesh validity checks

Usage:
    python local_evaluator.py original.obj simplified.obj
"""

import sys
import math
import warnings
import numpy as np
from dataclasses import dataclass
from typing import List, Tuple, Optional

warnings.warn(
    "local_evaluator.py is deprecated. Use src/evaluate.py (high-fidelity proxy evaluator) instead.",
    DeprecationWarning,
    stacklevel=2,
)

# ============================================================================
# Config
# ============================================================================

IMG_SIZE = 1024
CX, CY = 512.0, 512.0  # principal point
FX, FY = 800.0, 800.0  # focal length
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
BG_NORMAL = np.array([0.0, 0.0, 0.0])  # maps to (127.5, 127.5, 127.5)
BG_DEPTH = 255.0

# Thresholds
FINAL_SSIM_THRESHOLD = 0.9
HAUSDORFF_THRESHOLD_RATIO = 0.05  # 5% of AABB diagonal


# ============================================================================
# Mesh Data Structures
# ============================================================================

@dataclass
class Mesh:
    vertices: np.ndarray   # (V, 3) float64
    faces: np.ndarray      # (F, 3) int64 (0-indexed)

    @property
    def num_vertices(self) -> int:
        return len(self.vertices)

    @property
    def num_faces(self) -> int:
        return len(self.faces)

    def aabb_diagonal(self) -> float:
        vmin = self.vertices.min(axis=0)
        vmax = self.vertices.max(axis=0)
        extents = vmax - vmin
        return float(np.sqrt(np.sum(extents ** 2)))

    def face_normals(self) -> np.ndarray:
        """Compute flat face normals (not normalized, area-weighted)."""
        v = self.vertices
        f = self.faces
        a = v[f[:, 0]]
        b = v[f[:, 1]]
        c = v[f[:, 2]]
        ab = b - a
        ac = c - a
        normals = np.cross(ab, ac)
        # Normalize
        lengths = np.linalg.norm(normals, axis=1, keepdims=True)
        lengths = np.where(lengths < 1e-30, 1.0, lengths)
        return normals / lengths


# ============================================================================
# Mesh I/O
# ============================================================================

def load_obj(filepath: str) -> Mesh:
    """Load a mesh from Kattis OBJ format."""
    with open(filepath, 'rb') as f:
        data = f.read()
    tokens = data.split()
    nv = int(tokens[0])
    nf = int(tokens[1])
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
    return Mesh(vertices, faces)


def load_obj_from_stdin() -> Mesh:
    """Load mesh from stdin (bytes)."""
    data = sys.stdin.buffer.read()
    tokens = data.split()
    nv = int(tokens[0])
    nf = int(tokens[1])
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
    return Mesh(vertices, faces)


# ============================================================================
# Camera Transform & Projection
# ============================================================================

def look_at_matrix(eye: Tuple[float, float, float],
                   center: Tuple[float, float, float] = (0, 0, 0),
                   up: Tuple[float, float, float] = (0, 1, 0)) -> np.ndarray:
    """
    Build a view matrix (world→camera) for a camera at `eye` looking at
    `center`. Returns 4x4 matrix.
    """
    eye = np.array(eye, dtype=np.float64)
    center = np.array(center, dtype=np.float64)
    up = np.array(up, dtype=np.float64)

    fwd = center - eye
    fwd_norm = np.linalg.norm(fwd)
    if fwd_norm < 1e-10:
        fwd = np.array([0.0, 0.0, -1.0])
    else:
        fwd = fwd / fwd_norm

    # If forward is parallel to up, use an alternative up vector
    if abs(np.dot(fwd, up)) > 0.999:
        up = np.array([0.0, 0.0, 1.0]) if abs(fwd[1]) > 0.99 else np.array([0.0, 1.0, 0.0])

    right = np.cross(fwd, up)
    right_norm = np.linalg.norm(right)
    if right_norm < 1e-10:
        right = np.array([1.0, 0.0, 0.0])
    else:
        right = right / right_norm
    new_up = np.cross(right, fwd)

    # View matrix: translates eye to origin, then rotates
    view = np.eye(4, dtype=np.float64)
    view[0, :3] = right
    view[1, :3] = new_up
    view[2, :3] = -fwd
    view[:3, 3] = -np.array([np.dot(right, eye),
                              np.dot(new_up, eye),
                              np.dot(-fwd, eye)])
    return view


def transform_vertices(vertices: np.ndarray, view_matrix: np.ndarray) -> np.ndarray:
    """Transform vertices from world space to camera space."""
    n = len(vertices)
    v4 = np.column_stack([vertices, np.ones(n, dtype=np.float64)])
    cam = v4 @ view_matrix.T
    return cam[:, :3]


def project_vertices(cam_vertices: np.ndarray) -> np.ndarray:
    """
    Perspective project camera-space vertices to screen coordinates.
    Returns (N, 3) with columns (u, v, z_cam).
    Camera looks along -Z (OpenGL convention), so project x,y with -z.
    """
    x, y, z = cam_vertices[:, 0], cam_vertices[:, 1], cam_vertices[:, 2]
    # depth along viewing direction: -z (OpenGL convention: camera faces -Z)
    depth = -z
    depth_safe = np.where(np.abs(depth) < 1e-10, np.sign(depth) * 1e-10, depth)
    u = FX * x / depth_safe + CX
    v = FY * y / depth_safe + CY
    return np.column_stack([u, v, depth])


# ============================================================================
# Software Rasterizer
# ============================================================================

def rasterize_view(vertices_cam: np.ndarray, faces: np.ndarray,
                   face_normals: np.ndarray,
                   img_size: int = IMG_SIZE) -> Tuple[np.ndarray, np.ndarray]:
    """
    Rasterize a single view. Returns (normal_map, depth_map).

    normal_map: (H, W, 3) float64, RGB normal values in [0, 255]
    depth_map:  (H, W)   float64, depth values
    """
    projected = project_vertices(vertices_cam)  # (V, 3): (u, v, depth)

    # Guard against NaN/Inf in projection
    if np.any(~np.isfinite(projected)):
        # Return blank images for invalid views
        normal_map = np.full((img_size, img_size, 3),
                             (BG_NORMAL + np.array([1.0, 1.0, 1.0])) * 127.5, dtype=np.float64)
        depth_map = np.full((img_size, img_size), BG_DEPTH, dtype=np.float64)
        return normal_map, depth_map

    # Initialize buffers
    normal_map = np.full((img_size, img_size, 3), BG_NORMAL, dtype=np.float64)
    depth_map = np.full((img_size, img_size), BG_DEPTH, dtype=np.float64)
    # For z-buffer: store smallest depth (closest to camera) = largest z_cam (most negative z)
    # Actually we want closest depth. depth = -z, so largest (most positive) depth in
    # camera's view direction. We store 1/z for perspective-correct interpolation.
    z_buffer = np.full((img_size, img_size), -np.inf, dtype=np.float64)

    # Process each face
    for fi in range(len(faces)):
        i0, i1, i2 = faces[fi]
        u0, v0, z0 = projected[i0]
        u1, v1, z1 = projected[i1]
        u2, v2, z2 = projected[i2]

        # Bounding box
        umin = max(0, int(math.floor(min(u0, u1, u2))))
        umax = min(img_size - 1, int(math.ceil(max(u0, u1, u2))))
        vmin = max(0, int(math.floor(min(v0, v1, v2))))
        vmax = min(img_size - 1, int(math.ceil(max(v0, v1, v2))))

        if umin > umax or vmin > vmax:
            continue

        # Normal for this face
        fn = face_normals[fi]

        # Edge functions for barycentric
        # (using cross product for area)
        for v in range(vmin, vmax + 1):
            for u in range(umin, umax + 1):
                # Sample at pixel center
                px, py = u + 0.5, v + 0.5

                # Barycentric coordinates
                # Area of whole triangle
                area = (u1 - u0) * (v2 - v0) - (u2 - u0) * (v1 - v0)
                if abs(area) < 1e-12:
                    continue

                w0 = ((u1 - px) * (v2 - py) - (u2 - px) * (v1 - py)) / area
                w1 = ((u2 - px) * (v0 - py) - (u0 - px) * (v2 - py)) / area
                w2 = 1.0 - w0 - w1

                # Check if inside triangle
                if w0 < 0 or w1 < 0 or w2 < 0:
                    continue

                # Perspective-correct depth interpolation
                # 1/z = w0/z0 + w1/z1 + w2/z2
                # But recall: z here is depth = -z_cam, which is the distance along
                # viewing direction. For perspective correction, we use the camera-space
                # z (which is negative). The depth map stores the interpolated depth.
                # Use camera-space z directly for interpolation
                z_cam0, z_cam1, z_cam2 = vertices_cam[i0, 2], vertices_cam[i1, 2], vertices_cam[i2, 2]
                # Perspective-correct: interpolate -1/z_cam (since z_cam is negative, -z_cam is positive depth)
                # Actually we interpolate 1/(camera z) which for OpenGL is typically -1/z
                # Let's use 1/z_cam where z_cam is negative
                inv_z0 = 1.0 / z_cam0 if abs(z_cam0) > 1e-12 else 1e12
                inv_z1 = 1.0 / z_cam1 if abs(z_cam1) > 1e-12 else 1e12
                inv_z2 = 1.0 / z_cam2 if abs(z_cam2) > 1e-12 else 1e12
                inv_z = w0 * inv_z0 + w1 * inv_z1 + w2 * inv_z2
                if abs(inv_z) < 1e-12:
                    continue
                z_interp = 1.0 / inv_z  # camera space z (negative)
                depth_val = -z_interp    # positive depth

                # Depth test (closer = larger depth_val)
                if depth_val > z_buffer[v, u]:
                    z_buffer[v, u] = depth_val
                    # Normal map: flat shading
                    normal_rgb = (fn + np.array([1.0, 1.0, 1.0])) * 127.5
                    normal_rgb = np.clip(normal_rgb, 0, 255)
                    normal_map[v, u] = normal_rgb
                    depth_map[v, u] = depth_val

    return normal_map, depth_map


# ============================================================================
# SSIM Computation
# ============================================================================

def gaussian_window(size: int = WINDOW_SIZE, sigma: float = 1.5) -> np.ndarray:
    """Create a 2D Gaussian window."""
    ax = np.arange(-(size // 2), size // 2 + 1, dtype=np.float64)
    xx, yy = np.meshgrid(ax, ax)
    kernel = np.exp(-(xx**2 + yy**2) / (2.0 * sigma**2))
    return kernel / kernel.sum()


_GAUSS_WIN = gaussian_window()


def compute_ssim(img1: np.ndarray, img2: np.ndarray,
                 win: np.ndarray = _GAUSS_WIN) -> float:
    """
    Compute SSIM between two images.
    img1, img2: (H, W) or (H, W, C) float64 arrays in [0, 255].
    Returns mean SSIM over foreground windows only.
    """
    if img1.ndim == 3 and img2.ndim == 3:
        # RGB: compute per-channel and average
        assert img1.shape[2] == img2.shape[2]
        ssim_vals = []
        for c in range(img1.shape[2]):
            ssim_vals.append(compute_ssim(img1[:, :, c], img2[:, :, c], win))
        return float(np.mean(ssim_vals))

    H, W = img1.shape
    pad = WINDOW_SIZE // 2
    k = WINDOW_SIZE

    # Pad images
    p1 = np.pad(img1, pad, mode='edge')
    p2 = np.pad(img2, pad, mode='edge')

    # Determine foreground mask: center pixel is NOT background in at least one image
    # Background for normal map: (127.5, 127.5, 127.5) per channel
    # For depth map: 255.0
    # We determine per-channel for this function

    # Slide window and compute SSIM
    ssim_map = np.zeros((H, W), dtype=np.float64)
    fg_mask = np.zeros((H, W), dtype=bool)

    for i in range(H):
        for j in range(W):
            # Check if this is a foreground window
            center1 = img1[i, j]
            center2 = img2[i, j]
            # Skip if BOTH are background
            # (caller should define what "background" means)
            # We'll let caller handle this via separate masks
            fg_mask[i, j] = True  # default

            # Extract patches
            patch1 = p1[i:i + k, j:j + k].astype(np.float64)
            patch2 = p2[i:i + k, j:j + k].astype(np.float64)

            mu1 = np.sum(patch1 * win)
            mu2 = np.sum(patch2 * win)
            sigma1_sq = np.sum(win * (patch1 - mu1) ** 2)
            sigma2_sq = np.sum(win * (patch2 - mu2) ** 2)
            sigma12 = np.sum(win * (patch1 - mu1) * (patch2 - mu2))

            numerator = (2.0 * mu1 * mu2 + C1) * (2.0 * sigma12 + C2)
            denominator = (mu1**2 + mu2**2 + C1) * (sigma1_sq + sigma2_sq + C2)

            ssim_map[i, j] = numerator / max(denominator, 1e-12)

    return float(np.mean(ssim_map))


def compute_ssim_foreground(img1: np.ndarray, img2: np.ndarray,
                             bg_val1, bg_val2) -> float:
    """
    Compute SSIM only over windows whose center pixel is NOT background
    in BOTH images.

    bg_val1, bg_val2: background values for each image.
    For RGB images, pass per-pixel background masks instead.
    """
    H, W = img1.shape[:2]
    pad = WINDOW_SIZE // 2
    k = WINDOW_SIZE

    # Determine which windows to include
    if img1.ndim == 3:
        # RGB: background is (127.5, 127.5, 127.5) for normal maps
        is_bg1 = np.all(np.abs(img1 - bg_val1) < 1e-6, axis=2)
        is_bg2 = np.all(np.abs(img2 - bg_val2) < 1e-6, axis=2)
    else:
        # Grayscale: depth map, background = 255
        is_bg1 = np.abs(img1 - bg_val1) < 1e-6
        is_bg2 = np.abs(img2 - bg_val2) < 1e-6

    both_bg = is_bg1 & is_bg2
    include = ~both_bg  # include if NOT both background

    if not include.any():
        return 1.0  # no foreground pixels

    # Pad images
    if img1.ndim == 3:
        pad_width1 = ((pad, pad), (pad, pad), (0, 0))
    else:
        pad_width1 = ((pad, pad), (pad, pad))
    if img2.ndim == 3:
        pad_width2 = ((pad, pad), (pad, pad), (0, 0))
    else:
        pad_width2 = ((pad, pad), (pad, pad))
    p1 = np.pad(img1, pad_width1, mode='edge')
    p2 = np.pad(img2, pad_width2, mode='edge')

    win = _GAUSS_WIN
    ssim_vals = []

    for i in range(H):
        for j in range(W):
            if not include[i, j]:
                continue
            if img1.ndim == 3:
                # RGB: compute per channel
                ch_ssims = []
                for c in range(img1.shape[2]):
                    patch1 = p1[i:i + k, j:j + k, c].astype(np.float64)
                    patch2 = p2[i:i + k, j:j + k, c].astype(np.float64)
                    ch_ssims.append(_ssim_patch(patch1, patch2, win))
                ssim_vals.append(np.mean(ch_ssims))
            else:
                patch1 = p1[i:i + k, j:j + k].astype(np.float64)
                patch2 = p2[i:i + k, j:j + k].astype(np.float64)
                ssim_vals.append(_ssim_patch(patch1, patch2, win))

    if not ssim_vals:
        return 1.0
    return float(np.mean(ssim_vals))


def _ssim_patch(patch1: np.ndarray, patch2: np.ndarray,
                win: np.ndarray) -> float:
    """Compute SSIM for a single patch."""
    mu1 = np.sum(patch1 * win)
    mu2 = np.sum(patch2 * win)
    sigma1_sq = np.sum(win * (patch1 - mu1) ** 2)
    sigma2_sq = np.sum(win * (patch2 - mu2) ** 2)
    sigma12 = np.sum(win * (patch1 - mu1) * (patch2 - mu2))
    numerator = (2.0 * mu1 * mu2 + C1) * (2.0 * sigma12 + C2)
    denominator = (mu1**2 + mu2**2 + C1) * (sigma1_sq + sigma2_sq + C2)
    if denominator < 1e-12:
        return 1.0
    return float(numerator / denominator)


# ============================================================================
# Hausdorff Distance
# ============================================================================

def hausdorff_distance(mesh1: Mesh, mesh2: Mesh) -> float:
    """
    Compute symmetric Hausdorff distance between two meshes.
    Uses vertex sampling for efficiency (exact for vertex sets).
    """
    v1 = mesh1.vertices
    v2 = mesh2.vertices

    # d(A->B): max over A of min distance to B
    # Using brute-force for now (can optimize with KD-tree)
    d_1to2 = 0.0
    for i in range(len(v1)):
        dists = np.sqrt(np.sum((v2 - v1[i]) ** 2, axis=1))
        d_1to2 = max(d_1to2, np.min(dists))

    d_2to1 = 0.0
    for i in range(len(v2)):
        dists = np.sqrt(np.sum((v1 - v2[i]) ** 2, axis=1))
        d_2to1 = max(d_2to1, np.min(dists))

    return max(d_1to2, d_2to1)


# ============================================================================
# Mesh Validity
# ============================================================================

def validate_mesh(original: Mesh, simplified: Mesh) -> Tuple[bool, List[str]]:
    """Check all constraints. Returns (valid, error_messages)."""
    errors = []

    # Vertex count
    if simplified.num_vertices < 1:
        errors.append("Vertex count < 1")
    if simplified.num_vertices > original.num_vertices:
        errors.append(f"Vertex count {simplified.num_vertices} > original {original.num_vertices}")

    # Non-degenerate faces
    v = simplified.vertices
    f = simplified.faces
    a = v[f[:, 0]]
    b = v[f[:, 1]]
    c = v[f[:, 2]]
    areas = np.linalg.norm(np.cross(b - a, c - a), axis=1) * 0.5
    if np.any(areas < 1e-15):
        errors.append(f"Degenerate faces found: {np.sum(areas < 1e-15)} faces with zero area")

    # Valid indices
    if f.max() >= simplified.num_vertices or f.min() < 0:
        errors.append("Face indices out of range")

    # Hausdorff distance
    h_dist = hausdorff_distance(original, simplified)
    diagonal = original.aabb_diagonal()
    threshold = HAUSDORFF_THRESHOLD_RATIO * diagonal
    if h_dist > threshold:
        errors.append(f"Hausdorff distance {h_dist:.6f} > {threshold:.6f} (5% × diagonal={diagonal:.6f})")

    # Note: Manifold check is complex; skipped for now (Kattis will catch it)

    return len(errors) == 0, errors


# ============================================================================
# Full Evaluation
# ============================================================================

def evaluate(original: Mesh, simplified: Mesh, verbose: bool = True) -> dict:
    """
    Run the full evaluation pipeline.
    Returns dict with FinalSSIM, compression_rate, score, is_valid, errors, etc.
    """
    # Validate
    is_valid, errors = validate_mesh(original, simplified)

    if not is_valid:
        if verbose:
            print("INVALID:", "; ".join(errors))
        return {
            'is_valid': False,
            'errors': errors,
            'final_ssim': 0.0,
            'compression_rate': 0.0,
            'score': 0.0,
            'per_view_ssims': [],
        }

    # Pre-compute original face normals
    orig_normals = original.face_normals()
    simp_normals = simplified.face_normals()

    per_view_ssims = []

    for view_idx, eye in enumerate(CAMERA_EYES):
        view_matrix = look_at_matrix(eye)
        proj_orig = transform_vertices(original.vertices, view_matrix)
        proj_simp = transform_vertices(simplified.vertices, view_matrix)

        # Project and rasterize
        n_map_orig, d_map_orig = rasterize_view(proj_orig, original.faces, orig_normals)
        n_map_simp, d_map_simp = rasterize_view(proj_simp, simplified.faces, simp_normals)

        # SSIM for normal map
        bg_n = np.array([127.5, 127.5, 127.5])
        ssim_n = compute_ssim_foreground(n_map_orig, n_map_simp, bg_n, bg_n)

        # SSIM for depth map
        ssim_d = compute_ssim_foreground(d_map_orig, d_map_simp, 255.0, 255.0)

        view_score = W_NORMAL * ssim_n + W_DEPTH * ssim_d
        per_view_ssims.append({
            'view': view_idx,
            'ssim_normal': ssim_n,
            'ssim_depth': ssim_d,
            'combined': view_score,
        })

        if verbose:
            print(f"  View {view_idx}: SSIM_N={ssim_n:.6f}, SSIM_D={ssim_d:.6f}, Combined={view_score:.6f}")

    final_ssim = float(np.mean([v['combined'] for v in per_view_ssims]))
    compression_rate = 100.0 - 100.0 * simplified.num_vertices / original.num_vertices
    score = compression_rate if final_ssim >= FINAL_SSIM_THRESHOLD else 0.0

    if verbose:
        print(f"\n  FinalSSIM: {final_ssim:.6f} (threshold: {FINAL_SSIM_THRESHOLD})")
        print(f"  Compression: {simplified.num_vertices}/{original.num_vertices} vertices → {compression_rate:.2f}%")
        print(f"  Score: {score:.2f}")

    return {
        'is_valid': is_valid,
        'errors': errors,
        'final_ssim': final_ssim,
        'compression_rate': compression_rate,
        'score': score,
        'per_view_ssims': per_view_ssims,
    }


# ============================================================================
# CLI
# ============================================================================

if __name__ == '__main__':
    if len(sys.argv) == 3:
        original = load_obj(sys.argv[1])
        simplified = load_obj(sys.argv[2])
    elif len(sys.argv) == 1:
        print("Reading mesh from stdin as simplified...")
        simplified = load_obj_from_stdin()
        print("Reading original from data/1.in...", file=sys.stderr)
        original = load_obj("data/1.in")
    else:
        print("Usage: python local_evaluator.py [original.obj simplified.obj]")
        print("       python local_evaluator.py < simplified.obj  (uses data/1.in as original)")
        sys.exit(1)

    result = evaluate(original, simplified)
    sys.exit(0 if result['is_valid'] and result['final_ssim'] >= FINAL_SSIM_THRESHOLD else 1)
