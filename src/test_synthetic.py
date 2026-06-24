import subprocess
import tempfile
import os
import sys
import json

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from proxy_evaluator.cli import main as eval_main

gens = [
    "gen_plane.py",
    "gen_cube.py",
    "gen_cylinder.py",
    "gen_sphere.py",
    "gen_torus.py",
    "gen_thin_shell.py",
    "gen_grid_hole.py",
    "gen_two_components.py",
]

for gen in gens:
    with tempfile.NamedTemporaryFile(mode='w', suffix='.in', delete=False) as f:
        orig_file = f.name
    with tempfile.NamedTemporaryFile(mode='w', suffix='.out', delete=False) as f:
        out_file = f.name
    try:
        with open(orig_file, 'w') as f:
            subprocess.run(['python', gen], stdout=f, check=True)
        with open(orig_file, 'rb') as fin, open(out_file, 'wb') as fout:
            subprocess.run(['./qem_v400.exe'], stdin=fin, stdout=fout, check=True)
        # evaluate
        rc = eval_main([orig_file, out_file, '--fast', '--res', '96', '--quiet', '--json'])
        with open(out_file) as f:
            header = f.readline().strip()
        print(f"{gen}: {header} rc={rc}")
    finally:
        os.unlink(orig_file)
        os.unlink(out_file)
