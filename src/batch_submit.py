#!/usr/bin/env python3
"""
Batch submit: creates solver copies with hardcoded target ratios and submits.
"""
import subprocess, sys, os, shutil
from pathlib import Path

TEMPLATE = Path("E:/IMC/imc2026/src/cluster_solver.cpp").read_text()
OUT_DIR = Path("E:/IMC/imc2026/submissions")
OUT_DIR.mkdir(exist_ok=True)

ratios = [float(r) for r in sys.argv[1:]] if len(sys.argv) > 1 else [0.1]

for ratio in ratios:
    # Create variant with hardcoded ratio
    code = TEMPLATE.replace(
        'double target_ratio = 0.03;',
        f'double target_ratio = {ratio};'
    )
    fname = OUT_DIR / f"cluster_r{int(ratio*100):03d}.cpp"
    fname.write_text(code)
    print(f"Created {fname}")

    # Submit
    env = os.environ.copy()
    if not env.get("KATTIS_USER") or not env.get("KATTIS_PASS"):
        raise RuntimeError("Set KATTIS_USER and KATTIS_PASS before submitting.")

    result = subprocess.run(
        ["bash", "E:/IMC/imc2026/src/submit.sh", str(fname)],
        env=env, capture_output=True, text=True, timeout=300
    )
    for line in result.stdout.split('\n'):
        if any(k in line for k in ['Submission ID', 'Status:', 'Score:', 'Final Result']):
            print(f"  {line.strip()}")
    print()
