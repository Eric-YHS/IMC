# IMC 2026 Problem B: Mesh Simplification

This repository tracks our work on IMC 2026 Problem B, `simplifygeometry`.
The task is to simplify 3D triangle meshes as aggressively as possible while
passing the official perceptual and geometric constraints.

Start here if you are reviewing the project for the first time:

- `src/history.md`: current state, best confirmed submission, tuning boundaries,
  failed ideas, and suggested next research directions.
- `src/ITERATION_LOG.md`: detailed Kattis iteration log for the high-scoring
  meshoptimizer/QEM line.
- `src/qem_v254.cpp`: best confirmed solver at the time of this handoff.
- `src/qem_v258.cpp`: compiled locally, but its submission was interrupted; do
  not treat it as a confirmed improvement.

## Current Best Confirmed Result

- Source: `src/qem_v254.cpp`
- Kattis submission: `19823138`
- Score: `76.138368`
- Verdict: `Accepted 7/7`
- Public standings when last checked: rank 21, displayed score `76.14`

The active optimization goal has been paused. The repository is prepared so a
new reviewer can understand the current algorithm and propose further
score-improvement directions.

## Problem Summary

Input is a triangle mesh:

```text
nv nf
v x y z
f i j k
```

Output is another triangle mesh with fewer vertices and valid faces. The
official score is dominated by vertex compression once the output passes the
hidden validity, Hausdorff-distance, and perceptual SSIM checks.

The only authoritative evaluator is Kattis. Local scripts are approximations
and are mainly useful for sanity checks.

## Repository Layout

```text
imc2026/
  README.md
  AGENT_HANDOFF.md
  data/                 sample input/output
  docs/                 problem and evaluation notes
  src/
    qem_v*.cpp          historical solver variants
    qem_v254.cpp        best confirmed solver
    meshoptimizer.h     vendored meshoptimizer header
    simplifier.cpp      vendored meshoptimizer simplifier implementation
    submit_one.sh       current single-file Kattis submit path
    submit.sh           compile, local sample run, then submit
    local_evaluator.py  approximate local evaluator
    fast_eval.py        faster approximate evaluator
    history.md          progress summary and next steps
    ITERATION_LOG.md    detailed experiment log
```

Generated binaries, cookies, CSRF-bearing HTML pages, and submission payloads
are intentionally ignored and should not be committed.

## Build

From PowerShell, using the MSYS2 toolchain that was used during iteration:

```powershell
& 'B:\msys2\usr\bin\bash.exe' -lc "export PATH=/ucrt64/bin:/usr/bin:/bin:`$PATH; cd /e/IMC/imc2026/src && g++ -std=c++11 -O3 -o qem_v254.exe qem_v254.cpp simplifier.cpp"
```

Run the sample:

```powershell
& 'B:\msys2\usr\bin\bash.exe' -lc "cd /e/IMC/imc2026/src && ./qem_v254.exe < ../data/1.in"
```

## Submit

Submission scripts require credentials in environment variables. Do not commit
credentials or cookie files.

```powershell
$env:KATTIS_USER='your-email@example.com'
$env:KATTIS_PASS='your-password'
$env:HOME='E:\IMC\imc2026\src\.home'
$env:TMPDIR='E:\IMC\imc2026\src\.tmp'
& 'B:\msys2\usr\bin\bash.exe' -lc "export PATH=/ucrt64/bin:/usr/bin:/bin:`$PATH; cd /e/IMC/imc2026/src && ./submit_one.sh qem_v254.cpp"
```

`submit_one.sh` automatically packages the compact meshoptimizer dependency
when a solver includes `meshoptimizer.h`.

## Local Proxy Evaluator

A new high-fidelity local proxy evaluator is available in `src/proxy_evaluator/`
and is intended to replace `src/local_evaluator.py` and `src/fast_eval.py`.
It matches the official Kattis evaluator more closely than the old scripts:

- **Watertight 2-manifold validation** — checks that every edge is shared by exactly 2 faces.
- **Surface-to-surface Hausdorff** — samples triangle surfaces and computes point-to-triangle distances, instead of just vertex-to-vertex distance.
- **Exact SSIM** — discrete 11×11 sliding window (Gaussian or uniform) with foreground masking per the official spec.
- **Faithful rasterizer** — 6 views, perspective-correct depth, flat-shading normal maps at configurable resolution.

Usage:

```bash
# Strict 1024×1024 evaluation
python src/evaluate.py --strict data/1.in data/1.ans

# Fast low-resolution screening
python src/evaluate.py --fast --res 256 data/1.in data/1.ans

# JSON output for automation
python src/evaluate.py --strict --json data/1.in data/1.ans
```

### Calibration against Kattis

Fetch the group-level result for a submission:

```bash
python -m proxy_evaluator.calibrate info --submission-id 19823138
```

Compare local files against a submission:

```bash
python -m proxy_evaluator.calibrate compare \
  --submission-id 19823138 \
  --cases cases.json
```

`cases.json` maps case numbers to `{original, simplified}` paths, for example:

```json
{
  "1": {"original": "data/1.in", "simplified": "data/1.ans"}
}
```

**Important limitation:** Kattis only exposes group-level scores for this
contest, not per-testcase numeric scores. The Sample group (case 1) reports
pass/fail only; the Secret group (cases 2-7) reports a single combined score.
Consequently, the local proxy can be fully calibrated against the Secret group
average only when outputs for cases 2-7 are available. For now, the Sample case
and hard invariants (passthrough → SSIM 1.0) confirm the proxy is behaving
correctly.

`src/local_evaluator.py` and `src/fast_eval.py` are kept for reference but now
emit deprecation warnings.

## Notes For Further Research

Parameter tuning around the small and mid-size meshoptimizer branches is mostly
exhausted. The largest likely remaining gains are algorithmic improvements in
the `nv >= 45000` custom edge-collapse branch, especially around better
perceptual safety margins, normal-aware collapse costs, and less conservative
large-mesh reduction. See `src/history.md` for the full reasoning.
