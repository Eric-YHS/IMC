# IMC 2026 Problem B workspace

This repository contains the solver, proxy evaluator, and experimentation scripts for IMC 2026 Problem B (mesh simplification).

## Repository layout

- `src/` — solver source code, submission scripts, synthetic mesh generators, and evaluation logs.
- `src/proxy_evaluator/` — local Python proxy evaluator that mirrors the official Kattis scoring pipeline.
- `src/scripts/` — helper scripts (icosphere generator, calibration updater).
- `memory/` — session memory stored outside the repository by Claude Code.

## Key solver files

- `src/qem_v400.cpp` — Feature-Patch Remesher implementing all phases from `0623.md`.
- `src/submit_one.sh` — single-submission script with source minification to fit Kattis's 128 KiB source limit.
- `src/ITERATION_LOG.md` — chronological Kattis submission log.
- `src/0623.md` — algorithm architecture plan.

## Synthetic validation

- `src/gen_*.py` — synthetic mesh generators.
- `src/test_synthetic_assert.py` — automated harness that asserts validity and score expectations.

Run locally:

```bash
cd src
g++ -O2 -std=c++17 -o qem_v400.exe qem_v400.cpp simplifier.cpp
python test_synthetic_assert.py
```

## Submitting to Kattis

Set credentials (do not commit them):

```bash
export KATTIS_USER=...
export KATTIS_PASS=...
./submit_one.sh qem_v400.cpp
```

## License / usage

This is a competition workspace. The code is provided as-is for educational and archival purposes.
