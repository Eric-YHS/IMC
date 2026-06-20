# Problem B — Perception-Aware Lossless Simplification of Million-Vertex 3D Meshes for Mobile Platforms

> Source: Kattis — The Second IMC Challenge sponsored by Huawei
> URL: https://imc2.kattis.com/contests/imc2-2/problems/simplifygeometry

---

## Business Background & Competition Overview

Balancing geometric complexity and visual fidelity is a core technical challenge for mobile 3D development, digital twin and other scenarios with strict real-time rendering performance requirements. In this competition, participants are required to compress high-complexity original high-poly meshes with millions of vertices as aggressively as possible – using as few vertices as they can – while keeping the result visually faithful to the original and maintaining complete basic topological structure.

Different from traditional geometry-deviation-oriented algorithms, this competition emphasizes **perception-driven optimization**. Participants shall adopt perceptual metrics (e.g., pixel-level rendering consistency, visual saliency features) to ensure the simplified mesh achieves visually indistinguishable effects from the original high-poly model in light-shadow performance, contour edges and key details.

---

## System Model: Standardized Virtual Photography Evaluator

To quantitatively measure the visual consistency between the simplified mesh M' and the original high-poly mesh M, the system integrates an offline rendering pipeline. Centered on the mesh origin, the evaluator places virtual cameras along six positive/negative axial directions in the 3D Cartesian coordinate system to build a multi-view sampling space.

### Camera Placement & View Indexing

For each view k ∈ {1, 2, 3, 4, 5, 6}, the camera viewpoint E is defined as:

```
E_k ∈ {(±D, 0, 0), (0, ±D, 0), (0, 0, ±D)}
```

- **D**: Fixed observation distance, D = 2.5 (model unit).
- **±X, ±Y, ±Z**: Cameras face the mesh origin from positive/negative directions of X, Y, Z axes respectively.

The input mesh is given pre-normalized: centered at the origin and scaled to lie within the unit sphere (‖v‖ ≤ 1). The evaluator renders these coordinates directly at distance D, with no further scaling or recentering.

### Multi-dimensional Visual Feature Extraction

The system generates **Normal Maps** and **Depth Maps** from light-shadow and geometric morphology dimensions to calculate SSIM (Structural Similarity Index Measure).

#### Normal Map (Light-shadow Undulation)

Surface normal determines light reflection effect. The evaluator uses **flat shading**: each triangular face has a single unit normal, and every pixel covered by that face is assigned this same face normal.

```
I_N(P) = (n_p + [1,1,1]ᵀ) × 127.5
```

- n_p: Unit normal of the triangular face covering pixel p, components range [-1, 1]
- [1,1,1]: Offset to normalize range to [0, 2]
- Multiply by 127.5: Remap to [0, 255] for standard RGB pixel values

#### Depth Map (Contour Morphology)

Records the depth value z (distance along the camera's viewing axis) at each pixel. For any pixel p inside a triangular face, the depth is obtained by **perspective-correct** interpolation of the three vertex depth values:

```
I_D(p) = Interpolate(z₀, z₁, z₂)
```

The reciprocal 1/z is interpolated linearly in screen space (not z itself).

#### Attribute Sampling: 3D → 2D

**Perspective Projection Formula** (OpenGL standard, camera facing -Z):

```
u = fₓ · x/z + cᵤ
v = fᵧ · y/z + cᵥ
```

- (x, y, z): 3D coordinates in camera space
- fₓ, fᵧ: Virtual camera focal length, fixed at 800.0 px
- cᵤ, cᵥ: Principal point offset = (512, 512) (half of 1024×1024)

**Barycentric Coordinate Interpolation** for depth:

```
P = w₀·p₀ + w₁·p₁ + w₂·p₂
```

```
z_P = 1 / (w₀/z₀ + w₁/z₁ + w₂/z₂)
```

The face normal is constant over the triangle and is written directly, with no interpolation.

### Background Pixel Attributes

| Map | Background Value | Rendered As |
|---|---|---|
| Normal Map | n_b = (0,0,0) | Neutral gray (127.5, 127.5, 127.5) |
| Depth Map | z_b = 255 | Far plane depth |

---

## Fixed Evaluator Camera Parameters

| Parameter | Symbol | Value | Description |
|---|---|---|---|
| Observation Distance | D | 2.5 | Distance from camera to mesh origin |
| Focal Length | fₓ, fᵧ | 800.0 px | Control projection scaling ratio |
| Background Depth | z_b | 255 | Far clipping plane depth value |
| Background Normal | n_b | (0,0,0) | Mapped to neutral gray |
| Feature Map Resolution | — | 1024 × 1024 | Fixed |
| Principal Point | (cᵤ, cᵥ) | (512, 512) | Image center |

---

## Constraints

### Mesh Validity Constraint
- Vertex count: 1 ≤ V' ≤ V (at least one vertex, no more than original)
- Manifold mesh: Each edge is shared by exactly two triangular faces (closed, watertight 2-manifold)
- Non-degenerate faces: All triangular faces have positive area
- Valid indices: All face indices are within vertex array range

### Geometric Deviation Constraint
```
d_H(M, M') ≤ 5% × Diagonal
```

- d_H(M, M'): Symmetric Hausdorff distance
  - d_H(M, M') = max(d⃗(M, M'), d⃗(M', M))
  - d⃗(A, B) = max_{a∈A} min_{b∈B} ‖a − b‖
- Diagonal: Spatial diagonal length of original mesh AABB
  - Diagonal = √(Lₓ² + Lᵧ² + L_z²)

---

## Optimization Objective

Subject to the constraints above, participants shall **minimize the vertex count** of the simplified mesh. A submission is valid only if its multi-view perceptual score stays at or above the threshold **FinalSSIM ≥ 0.9**.

```
FinalSSIM = Average⁶ᵢ₌₁ (ω_N · SSIM(I_N,i, I'_N,i) + ω_D · SSIM(I_D,i, I'_D,i))
```

| Component | Weight |
|---|---|
| Normal Map | ω_N = 0.5 |
| Depth Map | ω_D = 0.5 |

### SSIM Calculation Formula

```
SSIM(X,Y) = (2μₓμᵧ + c₁)(2σₓᵧ + c₂) / ((μₓ² + μᵧ² + c₁)(σₓ² + σᵧ² + c₂))
```

- μₓ, μᵧ: Mean pixel value inside 11×11 local sliding window
- σₓ, σᵧ: Local pixel variance
- σₓᵧ: Local cross-covariance
- c₁ = (k₁·L)², c₂ = (k₂·L)², where k₁=0.01, k₂=0.03, L=255

**Foreground-only averaging**: Windows whose center pixel is background in BOTH the original and simplified rendering are excluded. For RGB normal maps, SSIM is calculated on three color channels respectively, then averaged.

---

## Evaluation & Ranking Rules

### Validity Threshold
FinalSSIM ≥ 0.9. Submissions below the threshold get 0 points and are excluded from ranking.

### Compression Rate
```
CompressionRate = 100.0 − 100.0 × a_M' / a_M
```

where a_M' is vertex count of simplified mesh, and a_M is vertex count of original mesh.

### Ranking Priority
1. Filter valid meshes with FinalSSIM ≥ 0.9
2. Score per test case = CompressionRate
3. Final score = average across all test cases
4. Ties broken by time of last score-increasing submission

### Test Case Scale

| Case | V ≤ | F ≤ |
|---|---|---|
| 1 (sample) | 10 | 15 |
| 2 | 5,000 | 10,000 |
| 3 | 25,000 | 50,000 |
| 4 | 40,000 | 80,000 |
| 5 | 50,000 | 100,000 |
| 6 | 400,000 | 800,000 |
| 7 | 1,100,000 | 2,100,000 |

---

## Input Format

Input is read using standard input (stdin) in a slightly modified OBJ format:

```
V F
v x₁ y₁ z₁
...
v x_V y_V z_V
f v₁,₁ v₁,₂ v₁,₃
...
f v_F,₁ v_F,₂ v_F,₃
```

- 1 ≤ V ≤ 1.1·10⁶, 1 ≤ F ≤ 2.1·10⁶
- Each coordinate: −1 ≤ x, y, z ≤ 1, at most 15 decimal digits
- Pre-normalized: AABB centered at origin, every vertex within unit sphere
- Faces are 1-indexed
- Input is a closed, watertight 2-manifold with no degeneracy

## Output Format

Write simplified polygon to stdout in the same format. The output mesh must be manifold, no zero-area degenerate faces. Total output ≤ 100 MiB.

---

## Technical Environment

| Item | Value |
|---|---|
| CPU Time Limit | 21 seconds |
| Memory Limit | 2048 MB |
| Supported Languages | C, C++, Java, Python 3 |
| C++ Library | Eigen 5.0.0 (pre-installed) |

---

## Sample

### Input (9 vertices, 14 faces)
```
9 14
v 0.5 0.5 0.5
v 0.5 0.5 -0.5
v 0.5 -0.5 0.5
v 0.5 -0.5 -0.5
v -0.5 0.5 0.5
v -0.5 0.5 -0.5
v -0.5 -0.5 0.5
v -0.5 -0.5 -0.5
v 0.5 0.49 0.49
f 1 3 9
f 1 9 2
f 9 3 4
f 9 4 2
f 5 6 8
f 5 8 7
f 1 2 6
f 1 6 5
f 3 7 8
f 3 8 4
f 1 5 7
f 1 7 3
f 2 4 8
f 2 8 6
```

### Output (8 vertices, 12 faces)
```
8 12
v 0.5 0.5 0.5
v 0.5 0.5 -0.5
v 0.5 -0.5 0.5
v 0.5 -0.5 -0.5
v -0.5 0.5 0.5
v -0.5 0.5 -0.5
v -0.5 -0.5 0.5
v -0.5 -0.5 -0.5
f 1 3 4
f 1 4 2
f 5 6 8
f 5 8 7
f 1 2 6
f 1 6 5
f 3 7 8
f 3 8 4
f 1 5 7
f 1 7 3
f 2 4 8
f 2 8 6
```

**Explanation**: The simplified mesh removes a redundant vertex from the right face of original mesh without changing face normal and depth. FinalSSIM = 1, compression rate ≈ 11.11.
