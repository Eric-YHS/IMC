# Agent Handoff

The optimization run for IMC 2026 Problem B is currently paused.

Read these files first:

- `README.md`: repository overview, build, and submit instructions.
- `src/history.md`: current best result, confirmed parameter boundaries, known
  failures, and suggested next directions.
- `src/ITERATION_LOG.md`: detailed experiment log.

Current best confirmed solver:

- Source: `src/qem_v258.cpp` (also `src/qem_v254.cpp` — same score)
- Submission: `19825167` / `19825192`
- Score: `76.138368`
- Verdict: `Accepted 7/7`
- Key innovations: normal-aware meshopt + planar cleanup + three-tier targets

The v258 normal weight change (w=4 vs w=5) confirmed weight-independent.

New versions v259–v268 created 2026-06-21:
- EC path exploration: v259 (relax 45k-100k), v260 (aggressive >100k), v261 (combined)
- Mid target scan: v262 (38.5%), v263 (39.0%), v264 (40.0%)
- Large target tune: v265 (17.45%), v266 (17.46%), v267 (17.48%), v268 (17.50%)
All compiled. Awaiting Kattis submission. See `0621results.md` for full details.

Submission scripts require local environment variables:

```bash
# ⚠️ 凭据明文存储，请勿泄露到公共仓库
export KATTIS_USER="huangjh359@mail2.sysu.edu.cn"
export KATTIS_PASS="Hjh041016"
```

Do not commit credentials, cookie jars, saved Kattis HTML pages, generated
payload JSON, or compiled binaries.
