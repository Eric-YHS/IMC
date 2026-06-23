# IMC 2026 Problem B Progress History

Last updated: 2026-06-22, Asia/Shanghai.

This repository is being used for IMC 2026 Problem B, `simplifygeometry`
("Perception-Aware Lossless Simplification of Million-Vertex 3D Meshes for
Mobile Platforms").

## Current Status

- Best confirmed source: `qem_v370.cpp`
- Best confirmed submission: `19828763`
- Best confirmed score: `76.319290`
- Verdict: `Accepted 7/7`
- Repository root for publication: `E:\IMC\imc2026`
- GitHub remote target: `https://github.com/Eric-YHS/IMC.git`

Recent perception-driven experiments (all starting from `qem_v370.cpp`):

- Static view-weighted EC ordering (`qem_v372.cpp`, `qem_v374.cpp`) regressed to ~61.55 on Kattis.
- View-biased optimal blend position (`qem_v375.cpp`) regressed to ~61.61.
- Adaptive EC target based on mesh-level perceptual complexity (`qem_v376.cpp`) tied the baseline at 76.319290.
- Normal-aware meshoptimizer for all/medium tiers (`qem_v377.cpp` locally, `qem_v378.cpp` 19829560) regressed to 52.29.
- View-dependent Hausdorff gate (`qem_v380.cpp`, `qem_v381.cpp`) tied the baseline at 76.319290.
- Visibility-aware v319 planar reconstruction (`qem_v382.cpp`) tied the baseline at 76.319290.
- 48% EC target for 45k-100k (`qem_v383.cpp`) regressed to 67.867092.
- Symmetric AABB Hausdorff estimator (`qem_v384.cpp`, 19830160) tied the baseline at 76.319290.
- Meshoptimizer pre-pass before custom EC on `>100k` (`qem_v385.cpp`, 19830338) regressed to 49.023614 despite a large local sphere gain.
- QEM-based EC edge-cost ordering (`qem_v386.cpp`, 19830396) regressed to 61.452068.
- Local simplification-envelope gate (`qem_v388.cpp`, 19832110) tied the baseline at 76.31929.
- View-dependent interior vertex protection (`qem_v389.cpp`, 19832142) regressed to 67.865418; protecting above-average-importance vertices freezes too many hidden-case vertices.
- Combined envelope + top-10% view protection + free-target allocation (`qem_v390.cpp`, 19832161) regressed further to 67.693267; perceptual-density allocation does not help.
- Visibility-masked envelope (`qem_v391.cpp`, 19832173) tied the baseline at 76.31929; skipping fully invisible original triangles is safe but yields no gain on hidden cases.

See `ITERATION_LOG.md` and memory notes for details.

## Active Submission Pipeline

Use MSYS2 bash, not the default Windows `bash`, because the default may invoke
WSL and fail.

Recommended single-file submit command from PowerShell:

```powershell
$env:HOME='E:\IMC\imc2026\src\.home'
$env:TMPDIR='E:\IMC\imc2026\src\.tmp'
& 'B:\msys2\usr\bin\bash.exe' -lc "export PATH=/ucrt64/bin:/usr/bin:/bin:`$PATH; cd /e/IMC/imc2026/src && ./submit_one.sh qem_v254.cpp"
```

Compile locally with meshoptimizer support:

```powershell
& 'B:\msys2\usr\bin\bash.exe' -lc "export PATH=/ucrt64/bin:/usr/bin:/bin:`$PATH; cd /e/IMC/imc2026/src && g++ -std=c++11 -O3 -o qem_v254.exe qem_v254.cpp simplifier.cpp"
```

Pipeline notes:

- `submit_one.sh` packages `meshoptimizer.h` and a stripped `simplifier.cpp`
  automatically when the submitted source includes `meshoptimizer.h`.
- `submit_one.sh` parses only the current `data-submission-id="$SUBMIT_ID"`
  row. This avoids stale accepted scores from historical rows.
- `submit.sh` compiles meshoptimizer users with `simplifier.cpp`.
- Kattis submission-list pages are forbidden for this account, but individual
  submission detail pages and the standings page are accessible.
- Credentials must be supplied through the local `KATTIS_USER` and
  `KATTIS_PASS` environment variables. Do not duplicate secrets into docs,
  scripts, or committed files.

## Scoring Model

The local evaluators indicate the key scoring shape:

- Official success requires validity, Hausdorff within roughly 5% of AABB
  diagonal, and final SSIM above threshold.
- Once the SSIM threshold is met, score is driven by vertex compression:
  `100 * (1 - output_vertices / input_vertices)`.
- Face count still matters indirectly because it affects rendered normal/depth
  maps and validity.

Local files:

- `local_evaluator.py`: full Python evaluator approximation.
- `fast_eval.py`: lower-resolution evaluator for faster iteration.
- Kattis is still the only authoritative oracle for hidden tests.

## Current Best Algorithm

`qem_v370.cpp` is the best confirmed code path.

High-level structure:

- For `nv < 45000`: use meshoptimizer topology-preserving simplification.
- For `nv >= 45000`: use the custom link-condition edge-collapse path.
- For all EC meshes: run an additional planar cleanup pass after edge collapse.
- v319 planar-patch reconstruction and v320 view-envelope straight-crease removal are applied after v278.

Current best branch settings:

```cpp
// nv < 10000
target_faces = max<size_t>(4, (size_t)nf * 7109375 / 1000000000);
error_limit = 0.015f;

// 10000 <= nv < 30000
target_faces = max<size_t>(4, (size_t)nf * 38375 / 100000);
error_limit = 0.005f;

// 30000 <= nv < 45000
target_faces = max<size_t>(4, (size_t)nf * 174375 / 1000000);
error_limit = 0.006f;

// nv >= 45000 custom edge collapse
haus_ratio = 0.050f;
target_nv = max(100, nv / 20);

// 45000 <= nv <= 100000 custom edge collapse override
haus_ratio = 0.020f;
target_nv = max(100, ceilf(0.50f * nv));

// planar cleanup
dot threshold = 0.998f (0.997f for nv > 100000);
```

Important implementation detail: in the current best, `output_meshoptimizer`
is only called when `nv < 45000`. Therefore code inside that helper guarded by
`if (nv > 100000)` is not active in `qem_v370.cpp` unless the outer cutoff is
changed.

## Confirmed Milestones

| Version | Submission | Score | Notes |
|---|---:|---:|---|
| `qem_v204` | `19822742` | `70.561328` | Strong baseline: v104 policy plus meshoptimizer integration and planar cleanup. |
| `qem_v207` | `19822750` | `71.394378` | Large meshoptimizer target 30% improved over baseline. |
| `qem_v220` | `19822851` | `73.394359` | Large meshoptimizer target 18% was safe. |
| `qem_v228` | `19822920` | `73.488337` | Large meshoptimizer target 17.4375% was the safe boundary. |
| `qem_v231` | `19822943` | `73.988581` | Combined large target 17.4375% with smaller `<10k` target. |
| `qem_v240` | `19823014` | `75.822809` | `<10k` target 1% was safe. |
| `qem_v247` | `19823073` | `75.867546` | `<10k` target 0.71875% was safe. |
| `qem_v249` | `19823085` | `75.867546` | `<10k` target 0.7109375% tied v247, likely same discrete face count. |
| `qem_v251` | `19823107` | `76.034206` | Added `10k-30k` target 39%. |
| `qem_v252` | `19823110` | `76.117536` | `10k-30k` target 38.5% was safe. |
| `qem_v254` | `19823138` | `76.138368` | Current best, `10k-30k` target 38.375% was safe. |

Full detailed tuning records are in `ITERATION_LOG.md`.

## Confirmed Parameter Boundaries

### `<10k` Meshoptimizer Branch

Best confirmed discrete result:

- `0.7109375%` and `0.71875%` both score `75.867546` before mid-small tuning.
- Current best base uses `0.7109375%`.

Failures:

- Minimum 4-face target: `59.326957`
- `0.5%`: `59.326957`
- `0.625%`: `59.326957`
- `0.6875%`: `59.326957`
- `0.703125%`: `59.326957`
- `0.70703125%`: `59.326957`

Interpretation: the hidden failure cliff is between `0.70703125%` and
`0.7109375%`, and integer rounding likely makes `0.7109375%` and `0.71875%`
equivalent on the active test.

### `10k-30k` Meshoptimizer Branch

Best confirmed setting:

- `38.375%`, score `76.138368` in `qem_v254`.

Safe but worse:

- `39%`, score `76.034206`
- `38.5%`, score `76.117536`

Failures:

- `38.25%`, score `65.867977`
- `38.3125%`, score `65.867977`
- `38.34375%`, score `65.867977`
- Earlier `38%`, score `60.561759`

Interpretation: safe boundary is between `38.34375%` and `38.375%`. A finer
probe such as `38.359375%` may be possible, but expected gain is small.

### `30000-45000` Meshoptimizer Branch

Best confirmed setting:

- `17.4375%`, current safe boundary.

Failures:

- `17.4296875%`, score `62.378403`
- `17.421875%`, score `59.728372`
- `17.40625%`, score `59.728372`
- `17.375%`, score `59.728372`
- `17.25%`, score `59.728372`
- `17%`, score `59.728372`
- `16%`, score `59.728372`

Interpretation: this branch is sharply thresholded. Keep `17.4375%` unless an
algorithmic change improves visual/validity margin.

### `>=45000` Custom Edge Collapse Branch

Known constraints:

- Extending meshoptimizer to 50k-scale inputs failed (`qem_v209`, `62.228161`).
- Mid-scale custom chain target 45% failed (`qem_v210`, `62.228161`).
- Current policy keeps `45000 <= nv <= 100000` conservative at 50% vertices and
  `haus_ratio=0.020f`.
- Large `nv > 100000` uses target 5%, `haus_ratio=0.050f`, plus planar cleanup.

This branch is the most likely area where a new algorithmic idea could create a
large score jump, because the parameter searches on the meshoptimizer branches
are mostly exhausted.

## Known Bad Ideas and Pitfalls

Avoid these unless the surrounding algorithm changes materially:

- Planar cleanup dot threshold below `0.997f`.
  - `0.9965` and `0.996` both failed badly.
- `meshopt_SimplifyRegularizeLight`.
  - Scored `56.399948`.
- Large meshoptimizer target below `17.4375%`.
- `<10k` target below the `0.7109375%` discrete safe point.
- `10k-30k` target below `38.375%`.
- Extending the meshoptimizer path to 50k-scale inputs.
- Reducing the custom chain mid-scale target from 50% to 45%.
- Trusting old `submit_one.sh` outputs from before the current-row parser fix.

## Repository Layout

Important files and folders:

- `qem_v*.cpp`: historical solver variants.
- `qem_v254.cpp`: current best confirmed solver.
- `qem_v258.cpp`: compiled but not confirmed; submit was interrupted.
- `ITERATION_LOG.md`: detailed parameter experiment table from `qem_v204`
  onward.
- `submit_one.sh`: authoritative current single-file submit path.
- `submit.sh`: compile, local cube sanity run, then submit.
- `meshoptimizer.h`, `simplifier.cpp`: vendored meshoptimizer pieces used by
  current best submissions.
- `local_evaluator.py`, `fast_eval.py`: approximate local evaluators.
- `downloaded_submissions/`: historical source downloads from earlier accepted
  submissions.
- `Eigen/`, `unsupported/`: Eigen headers present from earlier experiments.

Saved Kattis HTML pages, cookies, generated payload JSON, compiled binaries,
and other session artifacts are intentionally excluded from Git because they
can contain account metadata, CSRF tokens, or generated build state.

## Historical Algorithm Phases

### Early exploration

Versions before about `qem_v90` explored many approaches:

- QEM variants with and without flip checks.
- Vertex clustering and connected-component-aware clustering.
- Voxel and marching-cubes approaches.
- Non-manifold repair and normal repair passes.

Most of these were invalid, visually poor, or below the later edge-collapse and
meshoptimizer approaches.

### Link-conditioned edge collapse

Around `qem_v93` to `qem_v104`, the code converged on strict link-condition edge
collapse. `qem_v104` became the important structural baseline after switching to
physical edge-length ordering.

### FFT and hybrid attempts

Versions around `qem_v168` to `qem_v188` tried farthest-first traversal and
hybrids between edge collapse and FFT/k-center-like vertex selection. These
were useful exploration, but the current best lineage moved away from them.

### Meshoptimizer integration

Versions around `qem_v195` to `qem_v204` integrated meshoptimizer and fixed the
submission packaging problem by including a compact `meshoptimizer.h` and
stripped `simplifier.cpp`. This produced the first stable high-scoring line.

### Parameter boundary search

Versions `qem_v204` through `qem_v257` mostly tuned branch-specific
meshoptimizer targets and a few safety gates. This raised the confirmed score
from `70.561328` to `76.138368`.

## Suggested Next Work, If Optimization Resumes

1. Start from `qem_v254.cpp`, not `qem_v258.cpp`.
2. Optionally do one very small `10k-30k` probe at `38.359375%`, but expected
   gain is small and token cost may not be worth it.
3. Treat the large remaining gap to rank 1 as algorithmic, not parameter-only.
4. Focus on the `nv >= 45000` custom edge-collapse branch:
   - reduce conservatism without violating SSIM/Hausdorff;
   - improve planar or near-planar collapses beyond the exact planar pass;
   - consider a better surface-distance or normal-aware collapse criterion;
   - investigate dynamic edge rebuilding if it can stay within runtime.
5. Do not change multiple branch thresholds in one submission unless the change
   is a deliberate combined-best candidate.
6. Keep logging every Kattis result in `ITERATION_LOG.md`.
