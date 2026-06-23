#!/usr/bin/env python3
"""Generate a large icosphere test mesh for the EC branch (nv >= 45000)."""

import sys
import math


def normalize(v):
    x, y, z = v
    d = math.sqrt(x * x + y * y + z * z)
    return (x / d, y / d, z / d)


def midpoint(a, b, cache, verts):
    key = (min(a, b), max(a, b))
    if key in cache:
        return cache[key]
    x = (verts[a][0] + verts[b][0]) * 0.5
    y = (verts[a][1] + verts[b][1]) * 0.5
    z = (verts[a][2] + verts[b][2]) * 0.5
    idx = len(verts)
    verts.append(normalize((x, y, z)))
    cache[key] = idx
    return idx


def make_icosphere(subdiv):
    # Icosahedron vertices
    t = (1.0 + math.sqrt(5.0)) / 2.0
    verts = [
        normalize((-1, t, 0)),
        normalize((1, t, 0)),
        normalize((-1, -t, 0)),
        normalize((1, -t, 0)),
        normalize((0, -1, t)),
        normalize((0, 1, t)),
        normalize((0, -1, -t)),
        normalize((0, 1, -t)),
        normalize((t, 0, -1)),
        normalize((t, 0, 1)),
        normalize((-t, 0, -1)),
        normalize((-t, 0, 1)),
    ]
    faces = [
        (0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11),
        (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6), (7, 1, 8),
        (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9),
        (4, 9, 5), (2, 4, 11), (6, 2, 10), (8, 6, 7), (9, 8, 1),
    ]
    cache = {}
    for _ in range(subdiv):
        new_faces = []
        for a, b, c in faces:
            ab = midpoint(a, b, cache, verts)
            bc = midpoint(b, c, cache, verts)
            ca = midpoint(c, a, cache, verts)
            new_faces.extend([
                (a, ab, ca),
                (b, bc, ab),
                (c, ca, bc),
                (ab, bc, ca),
            ])
        faces = new_faces
    return verts, faces


def write_mesh(path, verts, faces):
    with open(path, "w") as f:
        f.write(f"{len(verts)} {len(faces)}\n")
        for x, y, z in verts:
            f.write(f"v {x:.6f} {y:.6f} {z:.6f}\n")
        for a, b, c in faces:
            # Input format uses 1-based indices
            f.write(f"f {a + 1} {b + 1} {c + 1}\n")


if __name__ == "__main__":
    subdiv = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    path = sys.argv[2] if len(sys.argv) > 2 else "data/large_icosphere.in"
    verts, faces = make_icosphere(subdiv)
    print(f"subdivision={subdiv} nv={len(verts)} nf={len(faces)}")
    write_mesh(path, verts, faces)
