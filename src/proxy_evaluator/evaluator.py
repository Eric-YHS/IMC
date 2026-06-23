"""Main evaluation orchestration for the proxy evaluator."""

from __future__ import annotations

from typing import Dict, Any, List
import numpy as np

from .mesh import Mesh, load_obj, validate_mesh
from .hausdorff import mesh_hausdorff
from .renderer import render_views
from .ssim import compute_ssim


FINAL_SSIM_THRESHOLD = 0.9
HAUSDORFF_THRESHOLD_RATIO = 0.05
W_NORMAL = 0.5
W_DEPTH = 0.5


def evaluate(original: Mesh | str | bytes,
             simplified: Mesh | str | bytes,
             mode: str = "strict",
             resolution: int = 1024,
             ssim_mode: str = "gaussian",
             samples_per_tri: int = 4,
             hausdorff_k: int = 32,
             verbose: bool = True) -> Dict[str, Any]:
    """Evaluate simplified mesh against original per official rules.

    Parameters
    ----------
    original, simplified : Mesh, file path, or bytes
    mode : "strict" | "fast"
        strict uses resolution=1024 and all checks; fast uses configurable
        resolution (useful for screening).
    resolution : int
        Rendering resolution for fast mode.
    ssim_mode : "gaussian" | "uniform"
        SSIM window type.
    samples_per_tri : int
        Samples per triangle for Hausdorff surface sampling.
    hausdorff_k : int
        KDTree nearest-neighbor count for Hausdorff acceleration.
    verbose : bool
        Print per-view results.

    Returns
    -------
    dict with keys: is_valid, errors, final_ssim, compression_rate, score,
    per_view_ssims, hausdorff, hausdorff_threshold, validity_details
    """
    if isinstance(original, (str, bytes)):
        original = load_obj(original)
    if isinstance(simplified, (str, bytes)):
        simplified = load_obj(simplified)

    # AABB diagonal of original for Hausdorff threshold
    diagonal = original.aabb_diagonal()
    hausdorff_threshold = HAUSDORFF_THRESHOLD_RATIO * diagonal

    # Basic validation first (cheap, and avoids crashing Hausdorff on garbage input)
    is_valid, report = validate_mesh(original, simplified)
    if not is_valid:
        result: Dict[str, Any] = {
            "is_valid": False,
            "errors": report.errors,
            "validity_details": report.to_dict(),
            "hausdorff": None,
            "hausdorff_threshold": float(hausdorff_threshold),
            "final_ssim": 0.0,
            "compression_rate": 0.0,
            "score": 0.0,
            "per_view_ssims": [],
        }
        if verbose:
            print("INVALID:", "; ".join(report.errors))
        return result

    # Compute Hausdorff surface-to-surface distance
    hausdorff_dist = mesh_hausdorff(
        original.vertices, original.faces,
        simplified.vertices, simplified.faces,
        samples_per_tri=samples_per_tri,
        k_nearest=hausdorff_k,
    )

    # Full validation including Hausdorff
    is_valid, report = validate_mesh(
        original, simplified,
        hausdorff_distance=hausdorff_dist,
        hausdorff_threshold=hausdorff_threshold,
    )

    result = {
        "is_valid": is_valid,
        "errors": report.errors,
        "validity_details": report.to_dict(),
        "hausdorff": float(hausdorff_dist),
        "hausdorff_threshold": float(hausdorff_threshold),
        "final_ssim": 0.0,
        "compression_rate": 0.0,
        "score": 0.0,
        "per_view_ssims": [],
    }

    if not is_valid:
        if verbose:
            print("INVALID:", "; ".join(report.errors))
        return result

    # Render 6 views
    if verbose:
        print(f"Rendering at {resolution}x{resolution} ...")

    orig_normals, orig_depths = render_views(original.vertices, original.faces, resolution)
    simp_normals, simp_depths = render_views(simplified.vertices, simplified.faces, resolution)

    per_view = []
    for view_idx in range(6):
        ssim_n = compute_ssim(orig_normals[view_idx], simp_normals[view_idx],
                              is_normal_map=True, mode=ssim_mode)
        ssim_d = compute_ssim(orig_depths[view_idx], simp_depths[view_idx],
                              is_normal_map=False, mode=ssim_mode)
        combined = W_NORMAL * ssim_n + W_DEPTH * ssim_d
        per_view.append({
            "view": view_idx,
            "ssim_normal": float(ssim_n),
            "ssim_depth": float(ssim_d),
            "combined": float(combined),
        })
        if verbose:
            print(f"  View {view_idx}: N={ssim_n:.6f}, D={ssim_d:.6f}, Combined={combined:.6f}")

    final_ssim = float(np.mean([v["combined"] for v in per_view]))
    compression_rate = 100.0 - 100.0 * simplified.num_vertices / original.num_vertices
    score = compression_rate if final_ssim >= FINAL_SSIM_THRESHOLD else 0.0

    result.update({
        "final_ssim": final_ssim,
        "compression_rate": float(compression_rate),
        "score": float(score),
        "per_view_ssims": per_view,
    })

    if verbose:
        status = "PASS" if final_ssim >= FINAL_SSIM_THRESHOLD else "FAIL"
        print(f"\n  FinalSSIM: {final_ssim:.6f} (threshold {FINAL_SSIM_THRESHOLD}) [{status}]")
        print(f"  Compression: {simplified.num_vertices}/{original.num_vertices} vertices "
              f"-> {compression_rate:.4f}%")
        print(f"  Hausdorff: {hausdorff_dist:.6f} / {hausdorff_threshold:.6f}")
        print(f"  Score: {score:.4f}")

    return result
