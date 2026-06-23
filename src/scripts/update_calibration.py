#!/usr/bin/env python3
"""Append a Kattis submission result to calibration.json.

Intended to be called from submit_one.sh after a submission is judged.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Optional


def load_json_if_exists(path: Path) -> Dict[str, Any]:
    if not path.exists():
        return {}
    try:
        with open(path, "r", encoding="utf-8") as f:
            return json.load(f)
    except (json.JSONDecodeError, OSError):
        return {}


def append_calibration_record(
    calibration_path: Path,
    submission_id: str,
    version: str,
    status: str,
    score: Optional[float],
    local_file: Optional[Path] = None,
) -> Dict[str, Any]:
    """Append one record to calibration.json and return the updated data."""
    data = load_json_if_exists(calibration_path)
    if "records" not in data or not isinstance(data["records"], list):
        data["records"] = []

    record: Dict[str, Any] = {
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "submission_id": submission_id,
        "version": version,
        "status": status,
        "score": score,
    }

    if local_file and local_file.exists():
        local = load_json_if_exists(local_file)
        # The calibrate run-solver output is keyed by case number, e.g. {"1": {...}}
        if isinstance(local, dict):
            if "is_valid" in local:
                local_root = local
            else:
                # Take the first case as the representative local result
                local_root = next(
                    (v for v in local.values() if isinstance(v, dict)), {}
                )
            if local_root:
                record["local"] = {
                    "is_valid": local_root.get("is_valid"),
                    "final_ssim": local_root.get("final_ssim"),
                    "compression_rate": local_root.get("compression_rate"),
                    "score": local_root.get("score"),
                    "hausdorff": local_root.get("hausdorff"),
                    "ssim_mode": local_root.get("ssim_mode"),
                }

    data["records"].append(record)

    calibration_path.parent.mkdir(parents=True, exist_ok=True)
    with open(calibration_path, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2, ensure_ascii=False)

    return data


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        description="Append a Kattis submission result to calibration.json"
    )
    ap.add_argument("--id", required=True, help="Kattis submission ID")
    ap.add_argument("--ver", required=True, help="Local solver version (e.g. 254)")
    ap.add_argument("--status", required=True, help="Kattis status (Accepted, Wrong Answer, ...)")
    ap.add_argument(
        "--score",
        type=float,
        default=None,
        help="Kattis numeric score (e.g. 76.138368)",
    )
    ap.add_argument(
        "--local-file",
        type=Path,
        default=None,
        help="Optional JSON file with local proxy evaluator result",
    )
    ap.add_argument(
        "--calibration-file",
        type=Path,
        default=Path(__file__).parent.parent / "calibration.json",
        help="Path to calibration.json (default: src/calibration.json)",
    )
    return ap


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)

    data = append_calibration_record(
        calibration_path=args.calibration_file,
        submission_id=args.id,
        version=args.ver,
        status=args.status,
        score=args.score,
        local_file=args.local_file,
    )

    print(f"Calibration: recorded {args.id} (v{args.ver}) -> {args.status} score={args.score}")
    print(f"  Total records: {len(data['records'])}")
    print(f"  File: {args.calibration_file}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
