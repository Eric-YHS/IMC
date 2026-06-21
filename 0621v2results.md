# 0621v2 Results — Full Structured Simplification Stack

## v319 core official result

| Version | Kattis submission | Verdict | Score | Relative to v278 |
|---|---:|---|---:|---|
| `qem_v319` | [19826463](https://imc2.kattis.com/contests/imc2-2/submissions/19826463) | Accepted | **76.255732** | Tied at the published three-decimal precision (`v278`: 76.256) |

The first 0621v2 implementation is safe but did not produce a measurable leaderboard improvement. It preserves the confirmed `v278` result rather than crossing a new quality boundary.

## v319 core scope

`src/qem_v319.cpp` implements the explicit first delivery from `0621v2.md`:

- An analyzer reporting planar-face and largest-patch ratios, planar-interior ratio, crease and straight-crease ratios, six-axis silhouette-risk ratio, sampled thin-shell proxy, facetedness proxy, chosen mode, and reject-reason counts.
- Strict planar region growing with `normal_dot >= 0.9992`, a dynamically maintained area-weighted plane, `min(5e-5 * bbox_diag, 0.15 * median_edge)` plane tolerance, and a 64-face minimum patch size.
- Conservative patch surgery: a candidate must be an interior vertex, outside the patch boundary and its one-ring, outside a crease, outside the six axial-view silhouette proxy, and have a single simple one-ring cavity.
- Local cavity reconstruction via projected 2D simplicity testing and ear clipping. Every generated triangle must remain in the patch plane slab, be non-degenerate, and agree with the patch normal.
- An independent-set scheduler ensures simultaneous removals cannot share faces or one-ring vertices.
- `v278` is the per-instance fallback. The wrapper captures its output first and forwards it unchanged whenever patch mode is not selected or no surgery is accepted.

The two structural gates requested for the first stage are therefore active: local topology validity and the plane-slab envelope. The document deliberately schedules the complete rendered view envelope, knapsack scheduler, portfolio expansion, and crease-chain reconstruction after this core hypothesis has been validated.

## Validation

| Check | Result |
|---|---|
| C++11 `-O3` build | Passed |
| `data/1.in` fallback identity | Byte-identical to `v278` output |
| Local 256² six-view evaluation on `data/1.in` | FinalSSIM 1.0000; Hausdorff 0.0141 / 0.0866; score 11.11 |
| Synthetic 150×150 planar grid | Baseline: 8,655v / 17,039f; v319: 6,540v / 12,809f; 2,115 planar-interior vertices safely removed |
| Submission packaging dry run | 3 source files, 101,766 bytes (< 128 KiB) |
| Kattis | Accepted, 76.255732 |

## v319 interpretation

The synthetic planar case confirms the central patch-reconstruction claim: once the patch is demonstrably planar, retriangulating its interior removes vertices without moving the surface. The official score tying `v278` indicates that the hidden evaluation set did not expose enough eligible high-confidence planar interior after the baseline, or that the chooser correctly fell back on its higher-risk instances.

The appropriate next experiment was to add the remaining staged modules. That integrated completion and its official result are recorded below.

---

## v320 full-route completion

| Version | Kattis submission | Verdict | Score | Delta |
|---|---:|---|---:|---|
| qem_v319 | [19826463](https://imc2.kattis.com/contests/imc2-2/submissions/19826463) | Accepted | 76.255732 | Plane-Patch core |
| qem_v320 | [19826505](https://imc2.kattis.com/contests/imc2-2/submissions/19826505) | Accepted | **76.258340** | **+0.002608** |

qem_v320 completes the remaining 0621v2 modules on top of the conservative v319 core:

- Six fixed-axis perspective views at 96^2, producing SilIoU, normal/depth edge F1, foreground normal cosine, depth L1, worst-view penalty, and a combined proxy score.
- Structure Envelope for planar slabs and both planes incident to a crease chain.
- View Envelope with local six-view risk, cumulative 0.12 risk budget, global low-resolution proxy, and automatic rollback to v319 if any threshold fails.
- Perceptual Knapsack scheduling by removed_vertices / (epsilon + view_risk), with shared-one-ring and budget rejection reasons.
- Solver portfolio covering v278_safe, patch_mode in v319, crease_mode, and mixed_mode; all modes retain the earlier solver result as a fallback.
- Crease Graph Compression for degree-2 chains with at least six locally straight edges, high-silhouette chain freezing, and two-sided planar cavity reconstruction.

The original v278 static edge-collapse ordering is intentionally unchanged. The risk scheduler only selects structural patch and crease operations, so it does not repeat the known dynamic edge-ordering failure.

### Full-route validation

| Check | Result |
|---|---|
| C++11 O3 build | Passed |
| Existing sample | Output remains byte-identical to v278/v319 fallback; local 256^2 six-view SSIM is 1.0000 |
| Synthetic planar patch | 8,655v / 17,039f → 6,540v / 12,809f; 2,115 planar vertices removed |
| Synthetic two-plane crease | 39v / 48f → 36v / 42f; 3 chain vertices removed; proxy score, SilIoU, NormalEdgeF1, DepthEdgeF1, and NormalCos are all 1.0000 |
| Submission packaging | 3 source files, 114,758 bytes, below the 128 KiB limit |
| Official Kattis | qem_v320 Accepted, **76.258340** |

### Final conclusion

The complete integrated 0621v2 implementation is now officially validated. Its gain is small but positive, showing that the hidden set contains a limited amount of safely compressible structural redundancy. Further work should tune only one family at a time: patch tolerance, crease straightness/length, or the view-risk budget.
