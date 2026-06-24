import subprocess
import tempfile
import os
import sys
import json
import io

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from proxy_evaluator.cli import main as eval_main

gens = [
    ("gen_plane.py", True, 95.0, 0.05),
    ("gen_cube.py", True, 95.0, 0.15),
    ("gen_cylinder.py", True, None, 0.50),
    ("gen_sphere.py", True, None, 0.50),
    ("gen_torus.py", True, None, 0.50),
    ("gen_thin_shell.py", False, None, None),  # known fragile: thin shell may collapse to invalid
    ("gen_grid_hole.py", True, None, 0.90),
    ("gen_two_components.py", True, 95.0, None),
]

exe = './qem_v400.exe'
assert os.path.exists(exe), f'{exe} not found'

failures = []
for gen, expect_valid, min_score, max_retention in gens:
    with tempfile.NamedTemporaryFile(mode='w', suffix='.in', delete=False) as f:
        orig_file = f.name
    with tempfile.NamedTemporaryFile(mode='w', suffix='.out', delete=False) as f:
        out_file = f.name
    try:
        with open(orig_file, 'w') as f:
            subprocess.run(['python', gen], stdout=f, check=True)
        with open(orig_file) as f:
            in_header = f.readline().strip().split()
            in_v = int(in_header[0]) if in_header else -1
        with open(orig_file, 'rb') as fin, open(out_file, 'wb') as fout:
            subprocess.run([exe], stdin=fin, stdout=fout, check=True)
        rc = eval_main([orig_file, out_file, '--fast', '--res', '96', '--quiet', '--json'])
        with open(out_file) as f:
            header = f.readline().strip()
        parts = header.split()
        out_v = int(parts[0]) if parts else -1
        out_f = int(parts[1]) if len(parts) > 1 else -1

        buf = io.StringIO()
        old_stdout = sys.stdout
        sys.stdout = buf
        try:
            rc = eval_main([orig_file, out_file, '--fast', '--res', '96', '--quiet', '--json'])
        finally:
            sys.stdout = old_stdout
        result = json.loads(buf.getvalue())
        valid = result.get('is_valid', False)
        score = result.get('score', 0.0)

        retention = (out_v / in_v) if in_v > 0 else 1.0
        print(f"{gen}: {in_v}v -> {out_v}v ({retention*100:.1f}%) valid={valid} score={score:.2f} rc={rc}")

        if expect_valid and not valid:
            failures.append(f"{gen}: expected valid but got invalid ({result.get('errors')})")
        if min_score is not None and score < min_score:
            failures.append(f"{gen}: score {score:.2f} < {min_score}")
        if max_retention is not None:
            max_v = max(1, int(in_v * max_retention))
            if out_v > max_v:
                failures.append(f"{gen}: vertex retention too high: {out_v} > {max_v} (threshold {max_retention*100:.1f}%)")
    except Exception as e:
        failures.append(f"{gen}: exception {e}")
    finally:
        os.unlink(orig_file)
        os.unlink(out_file)

if failures:
    print("\nFAILURES:")
    for f in failures:
        print(" -", f)
    sys.exit(1)
else:
    print("\nAll synthetic assertions passed.")
    sys.exit(0)
