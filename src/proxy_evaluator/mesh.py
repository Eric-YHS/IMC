"""Mesh I/O, data structures, and validity checks for the proxy evaluator."""

from __future__ import annotations

import sys
from dataclasses import dataclass
from typing import List, Tuple, Optional, Union
import numpy as np


# ---------------------------------------------------------------------------
# Mesh data structure
# ---------------------------------------------------------------------------

@dataclass
class Mesh:
    """A triangle mesh with vertex positions and face indices (0-indexed)."""

    vertices: np.ndarray  # (V, 3) float64
    faces: np.ndarray     # (F, 3) int64

    def __post_init__(self):
        self.vertices = np.asarray(self.vertices, dtype=np.float64)
        self.faces = np.asarray(self.faces, dtype=np.int64)

    @property
    def num_vertices(self) -> int:
        return int(self.vertices.shape[0])

    @property
    def num_faces(self) -> int:
        return int(self.faces.shape[0])

    def copy(self) -> "Mesh":
        return Mesh(self.vertices.copy(), self.faces.copy())

    def aabb(self) -> Tuple[np.ndarray, np.ndarray]:
        return self.vertices.min(axis=0), self.vertices.max(axis=0)

    def aabb_diagonal(self) -> float:
        vmin, vmax = self.aabb()
        extents = vmax - vmin
        return float(np.sqrt(np.sum(extents * extents)))

    def face_normals(self, normalize: bool = True) -> np.ndarray:
        """Return (possibly unnormalized) face normals."""
        v = self.vertices
        f = self.faces
        a = v[f[:, 0]]
        b = v[f[:, 1]]
        c = v[f[:, 2]]
        n = np.cross(b - a, c - a)
        if normalize:
            norms = np.linalg.norm(n, axis=1, keepdims=True)
            n = np.divide(n, norms, out=n, where=norms > 0.0)
        return n

    def face_areas(self) -> np.ndarray:
        v = self.vertices
        f = self.faces
        a = v[f[:, 0]]
        b = v[f[:, 1]]
        c = v[f[:, 2]]
        return 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1)

    def edge_face_counts(self) -> np.ndarray:
        """Return array of (edge_key, count) sorted by key."""
        f = self.faces
        # Build canonical edge keys: pack two 32-bit vertex ids into one uint64.
        e0 = np.minimum(f[:, 0], f[:, 1])
        e1 = np.maximum(f[:, 0], f[:, 1])
        k01 = (e0.astype(np.uint64) << 32) | e1.astype(np.uint64)

        e0 = np.minimum(f[:, 1], f[:, 2])
        e1 = np.maximum(f[:, 1], f[:, 2])
        k12 = (e0.astype(np.uint64) << 32) | e1.astype(np.uint64)

        e0 = np.minimum(f[:, 2], f[:, 0])
        e1 = np.maximum(f[:, 2], f[:, 0])
        k20 = (e0.astype(np.uint64) << 32) | e1.astype(np.uint64)

        keys = np.concatenate([k01, k12, k20])
        keys_sorted = np.sort(keys)
        # Run-length encode
        boundaries = np.concatenate([[0], np.where(keys_sorted[1:] != keys_sorted[:-1])[0] + 1, [len(keys_sorted)]])
        unique_keys = keys_sorted[boundaries[:-1]]
        counts = boundaries[1:] - boundaries[:-1]
        return np.column_stack([unique_keys, counts])


# ---------------------------------------------------------------------------
# I/O
# ---------------------------------------------------------------------------

def load_obj(filepath_or_data: Union[str, bytes]) -> Mesh:
    """Load mesh from file path or raw bytes in Kattis OBJ format."""
    if isinstance(filepath_or_data, bytes):
        data = filepath_or_data
    else:
        with open(filepath_or_data, "rb") as f:
            data = f.read()

    tokens = data.split()
    if len(tokens) < 2:
        raise ValueError("Invalid mesh file: not enough tokens")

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
    """Load a mesh from sys.stdin.buffer."""
    return load_obj(sys.stdin.buffer.read())


def save_obj(mesh: Mesh, filepath_or_stream: Optional[Union[str, object]] = None) -> Optional[str]:
    """Write mesh to file path, stream, or return as string."""
    lines = [f"{mesh.num_vertices} {mesh.num_faces}"]
    verts = mesh.vertices
    for i in range(mesh.num_vertices):
        lines.append(f"v {verts[i, 0]:.10g} {verts[i, 1]:.10g} {verts[i, 2]:.10g}")
    faces = mesh.faces + 1
    for i in range(mesh.num_faces):
        lines.append(f"f {faces[i, 0]} {faces[i, 1]} {faces[i, 2]}")
    text = "\n".join(lines) + "\n"

    if filepath_or_stream is None:
        return text
    if isinstance(filepath_or_stream, str):
        with open(filepath_or_stream, "w") as f:
            f.write(text)
    else:
        filepath_or_stream.write(text)
    return None


# ---------------------------------------------------------------------------
# Validation
# ---------------------------------------------------------------------------

class ValidityReport:
    """Structured result from validate_mesh."""

    def __init__(self):
        self.errors: List[str] = []
        self.vertex_count_ok = False
        self.indices_ok = False
        self.degenerate_ok = False
        self.manifold_ok = False
        self.hausdorff_ok = False
        self.hausdorff_distance: Optional[float] = None
        self.hausdorff_threshold: Optional[float] = None

    @property
    def is_valid(self) -> bool:
        return len(self.errors) == 0

    def to_dict(self):
        return {
            "is_valid": self.is_valid,
            "errors": self.errors,
            "vertex_count_ok": self.vertex_count_ok,
            "indices_ok": self.indices_ok,
            "degenerate_ok": self.degenerate_ok,
            "manifold_ok": self.manifold_ok,
            "hausdorff_ok": self.hausdorff_ok,
            "hausdorff_distance": self.hausdorff_distance,
            "hausdorff_threshold": self.hausdorff_threshold,
        }


def validate_mesh(original: Mesh, simplified: Mesh,
                  hausdorff_distance: Optional[float] = None,
                  hausdorff_threshold: Optional[float] = None) -> Tuple[bool, ValidityReport]:
    """Validate simplified mesh against original per official rules.

    If hausdorff_distance/threshold are not provided, Hausdorff is not checked here
    (it is checked separately by the evaluator).
    """
    report = ValidityReport()
    errors: List[str] = []

    # Vertex count
    if simplified.num_vertices < 1:
        errors.append("Simplified mesh has no vertices")
    elif simplified.num_vertices > original.num_vertices:
        errors.append(
            f"Vertex count {simplified.num_vertices} exceeds original {original.num_vertices}"
        )
    else:
        report.vertex_count_ok = True

    # Face indices
    if simplified.num_faces > 0:
        if simplified.faces.min() < 0 or simplified.faces.max() >= simplified.num_vertices:
            errors.append("Face indices out of range")
        else:
            report.indices_ok = True
    else:
        report.indices_ok = True  # no faces to check

    # Non-degenerate faces
    if simplified.num_faces > 0:
        areas = simplified.face_areas()
        degenerate = np.sum(areas <= 1e-15)
        if degenerate > 0:
            errors.append(f"{degenerate} degenerate faces with zero area")
        else:
            report.degenerate_ok = True
    else:
        report.degenerate_ok = True

    # Watertight 2-manifold: every edge shared by exactly 2 faces
    if simplified.num_faces > 0:
        counts = simplified.edge_face_counts()
        bad = counts[counts[:, 1] != 2]
        if bad.shape[0] > 0:
            n_boundary = int(np.sum(bad[:, 1] < 2))
            n_nonmanifold = int(np.sum(bad[:, 1] > 2))
            parts = []
            if n_boundary:
                parts.append(f"{n_boundary} boundary edges")
            if n_nonmanifold:
                parts.append(f"{n_nonmanifold} non-manifold edges")
            errors.append(f"Mesh is not a watertight 2-manifold: {', '.join(parts)}")
        else:
            report.manifold_ok = True
    else:
        report.manifold_ok = True

    # Hausdorff (if caller supplied it)
    if hausdorff_distance is not None and hausdorff_threshold is not None:
        report.hausdorff_distance = float(hausdorff_distance)
        report.hausdorff_threshold = float(hausdorff_threshold)
        if hausdorff_distance > hausdorff_threshold + 1e-9:
            errors.append(
                f"Hausdorff distance {hausdorff_distance:.6f} exceeds threshold "
                f"{hausdorff_threshold:.6f} (5% of AABB diagonal)"
            )
        else:
            report.hausdorff_ok = True

    report.errors = errors
    return report.is_valid, report
