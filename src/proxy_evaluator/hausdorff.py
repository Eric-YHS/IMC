"""Surface-to-surface Hausdorff distance for mesh validity checking."""

from __future__ import annotations

import numpy as np
from scipy.spatial import KDTree


# ---------------------------------------------------------------------------
# Point-to-triangle distance
# ---------------------------------------------------------------------------

def point_to_triangle_distance(p: np.ndarray, tri: np.ndarray) -> float:
    """Minimum distance from point p to triangle defined by three vertices.

    Parameters
    ----------
    p : (3,) array
    tri : (3, 3) array, rows are triangle vertices a, b, c

    Returns
    -------
    float : squared distance (caller takes sqrt if needed)
    """
    a = tri[0]
    b = tri[1]
    c = tri[2]

    ab = b - a
    ac = c - a
    ap = p - a

    d1 = np.dot(ab, ap)
    d2 = np.dot(ac, ap)
    if d1 <= 0.0 and d2 <= 0.0:
        return float(np.sum(ap * ap))

    bp = p - b
    d3 = np.dot(ab, bp)
    d4 = np.dot(ac, bp)
    if d3 >= 0.0 and d4 <= d3:
        return float(np.sum(bp * bp))

    vc = d1 * d4 - d3 * d2
    if vc <= 0.0 and d1 >= 0.0 and d3 <= 0.0:
        v = d1 / (d1 - d3)
        return float(np.sum((a + v * ab - p) ** 2))

    cp = p - c
    d5 = np.dot(ab, cp)
    d6 = np.dot(ac, cp)
    if d6 >= 0.0 and d5 <= d6:
        return float(np.sum(cp * cp))

    vb = d5 * d2 - d1 * d6
    if vb <= 0.0 and d2 >= 0.0 and d6 <= 0.0:
        w = d2 / (d2 - d6)
        return float(np.sum((a + w * ac - p) ** 2))

    va = d3 * d6 - d5 * d4
    if va <= 0.0 and (d4 - d3) >= 0.0 and (d5 - d6) >= 0.0:
        w = (d4 - d3) / ((d4 - d3) + (d5 - d6))
        return float(np.sum((b + w * (c - b) - p) ** 2))

    # Point projects inside the triangle
    denom = 1.0 / (va + vb + vc)
    v = vb * denom
    w = vc * denom
    closest = a + v * ab + w * ac
    return float(np.sum((closest - p) ** 2))


# ---------------------------------------------------------------------------
# Triangle sampling
# ---------------------------------------------------------------------------

def sample_triangle_surface(vertices: np.ndarray, faces: np.ndarray,
                            samples_per_tri: int = 4) -> np.ndarray:
    """Sample points on the surface of a triangle mesh.

    samples_per_tri:
        - 1: triangle centroid only
        - 3: vertices only
        - 4: vertices + centroid (default)
        - 6: vertices + edge midpoints
        - 7: vertices + edge midpoints + centroid
        - >= 9: barycentric grid with approximately samples_per_tri points
    """
    v = vertices
    f = faces
    a = v[f[:, 0]]
    b = v[f[:, 1]]
    c = v[f[:, 2]]

    if samples_per_tri <= 4:
        parts = []
        if samples_per_tri in (3, 4, 6, 7):
            parts.extend([a, b, c])
        if samples_per_tri in (1, 4, 7):
            parts.append((a + b + c) / 3.0)
        if samples_per_tri == 6:
            parts.extend([(a + b) * 0.5, (b + c) * 0.5, (c + a) * 0.5])
        samples = np.concatenate(parts, axis=0)
    else:
        # Barycentric grid. Choose n such that n*(n+1)/2 >= samples_per_tri.
        n = int(np.ceil((np.sqrt(8 * samples_per_tri + 1) - 1) / 2))
        n = max(n, 2)
        weights = []
        for i in range(n):
            for j in range(n - i):
                k = n - i - j - 1
                # Normalize so that i+j+k corresponds to barycentric coordinates
                # Actually we want grid points inside the triangle.
                # Use barycentric coords (u, v, w) with u+v+w = 1, sampled on grid.
                u = i / (n - 1) if n > 1 else 1.0
                v_ = j / (n - 1) if n > 1 else 0.0
                w = 1.0 - u - v_
                if w >= -1e-9:
                    weights.append((u, v_, w))
        weights = np.array(weights, dtype=np.float64)
        # Remove near-duplicates at vertices
        samples = (
            weights[:, 0:1] * a[:, None, :]
            + weights[:, 1:2] * b[:, None, :]
            + weights[:, 2:3] * c[:, None, :]
        ).reshape(-1, 3)

    return samples


# ---------------------------------------------------------------------------
# Directed Hausdorff with KDTree acceleration
# ---------------------------------------------------------------------------

def directed_hausdorff(samples_a: np.ndarray,
                       vertices_b: np.ndarray,
                       faces_b: np.ndarray,
                       k_nearest: int = 32) -> float:
    """Compute max_{p in samples_a} min_{triangle in B} dist(p, tri_B)."""
    if samples_a.shape[0] == 0:
        return 0.0
    if faces_b.shape[0] == 0:
        return float(np.inf)

    # Triangle centroids for KDTree culling
    tri_b = vertices_b[faces_b]  # (F, 3, 3)
    centroids = tri_b.mean(axis=1)

    # Use a KDTree to find candidate triangles for each sample point.
    tree = KDTree(centroids)
    k = min(k_nearest, faces_b.shape[0])

    max_d2 = 0.0
    for p in samples_a:
        # Candidate triangles: k nearest centroids
        dists_c, idx = tree.query(p, k=k)
        if k == 1:
            idx = [idx]
            dists_c = [dists_c]

        # Compute exact point-to-triangle distance for candidates
        local_min = float("inf")
        for ti in idx:
            d2 = point_to_triangle_distance(p, tri_b[ti])
            if d2 < local_min:
                local_min = d2

        # Conservative check: if the closest candidate centroid distance is
        # roughly equal to the exact distance, we might be missing a closer
        # triangle. Expand search if needed.
        # We use a simple heuristic: if sqrt(local_min) < dists_c[-1] + 1e-9
        # then the k-th centroid was not closer than the best exact distance,
        # so the true nearest triangle is likely among the candidates.
        if np.sqrt(local_min) + 1e-9 >= dists_c[-1] and k < faces_b.shape[0]:
            # Expand to all triangles for this point (rare fallback)
            for ti in range(faces_b.shape[0]):
                d2 = point_to_triangle_distance(p, tri_b[ti])
                if d2 < local_min:
                    local_min = d2

        if local_min > max_d2:
            max_d2 = local_min

    return float(np.sqrt(max_d2))


def mesh_hausdorff(vertices_a: np.ndarray, faces_a: np.ndarray,
                   vertices_b: np.ndarray, faces_b: np.ndarray,
                   samples_per_tri: int = 4,
                   k_nearest: int = 32) -> float:
    """Symmetric Hausdorff distance between two mesh surfaces."""
    samples_a = sample_triangle_surface(vertices_a, faces_a, samples_per_tri)
    samples_b = sample_triangle_surface(vertices_b, faces_b, samples_per_tri)

    d_ab = directed_hausdorff(samples_a, vertices_b, faces_b, k_nearest)
    d_ba = directed_hausdorff(samples_b, vertices_a, faces_a, k_nearest)

    return max(d_ab, d_ba)
