"""Command-line interface for the proxy evaluator."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .evaluator import evaluate
from .mesh import load_obj, load_obj_from_stdin


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        description="High-fidelity local proxy evaluator for IMC 2026 Problem B"
    )
    ap.add_argument("original", nargs="?", help="Original mesh file")
    ap.add_argument("simplified", nargs="?", help="Simplified mesh file")
    ap.add_argument(
        "--strict", action="store_true",
        help="Strict mode: 1024x1024 full evaluation"
    )
    ap.add_argument(
        "--fast", action="store_true",
        help="Fast mode: configurable resolution for screening"
    )
    ap.add_argument(
        "--res", type=int, default=256,
        help="Resolution for fast mode (default: 256)"
    )
    ap.add_argument(
        "--ssim-mode", choices=["gaussian", "uniform"], default="gaussian",
        help="SSIM window type (default: gaussian)"
    )
    ap.add_argument(
        "--hausdorff-samples", type=int, default=4,
        help="Samples per triangle for Hausdorff (default: 4)"
    )
    ap.add_argument(
        "--hausdorff-k", type=int, default=32,
        help="KDTree nearest neighbors for Hausdorff (default: 32)"
    )
    ap.add_argument(
        "--json", action="store_true",
        help="Output result as JSON"
    )
    ap.add_argument(
        "--quiet", action="store_true",
        help="Suppress per-view output"
    )
    return ap


def main(argv: list[str] | None = None) -> int:
    ap = build_parser()
    args = ap.parse_args(argv)

    if args.strict:
        mode = "strict"
        resolution = 1024
    elif args.fast:
        mode = "fast"
        resolution = args.res
    else:
        # Default: strict
        mode = "strict"
        resolution = 1024

    # Load meshes
    if args.original and args.simplified:
        original = args.original
        simplified = args.simplified
    elif args.original:
        original = args.original
        simplified = "data/1.ans"
    elif args.simplified is None:
        # Read simplified from stdin, original from default
        simplified_data = sys.stdin.buffer.read()
        simplified = simplified_data
        original = "data/1.in"
    else:
        ap.error("Provide both original and simplified files, or read simplified from stdin")
        return 2

    result = evaluate(
        original, simplified,
        mode=mode,
        resolution=resolution,
        ssim_mode=args.ssim_mode,
        samples_per_tri=args.hausdorff_samples,
        hausdorff_k=args.hausdorff_k,
        verbose=not args.quiet,
    )

    if args.json:
        print(json.dumps(result, indent=2))
    else:
        if not args.quiet:
            pass  # evaluate() already printed
        else:
            # Minimal summary
            print(f"valid={result['is_valid']} "
                  f"ssim={result['final_ssim']:.6f} "
                  f"score={result['score']:.4f}")

    # Exit code: 0 if valid and passes SSIM threshold
    if result["is_valid"] and result["final_ssim"] >= 0.9:
        return 0
    return 1


if __name__ == "__main__":
    sys.exit(main())
