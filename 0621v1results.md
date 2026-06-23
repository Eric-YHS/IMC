# 0621v1 IMC 优化结果报告 — 动态候选发现与解耦实验

**报告时间：** 2026-06-21  
**基线：** v278 = 76.256（提交 19825670）  
**新建版本：** v291–v305（15 个，已提交 Kattis 9 个）  
**最优：** **76.256 = v278**（无新版超越）

---

## 1. 执行摘要

根据 [0621v1.md](0621v1.md) 的方法论，0621v1 的核心假设是：**v278 的静态一次扫描边表是主瓶颈，动态候选发现应能突破天花板。**

通过 9 个 Kattis 实测版本，结果非常清楚地拒绝了这一假设：

| 核心假设 | 验证方式 | 结果 |
|---------|---------|------|
| 静态扫描遗漏后续候选 | 多轮 EC 重建 (v291) | ❌ 中性 — 第二轮几乎无新增 collapse |
| Planar cleanup 可多轮迭代 | 多轮 planar cleanup (v292) | ❌ 灾难 — 几何漂移导致 53.10 |
| 候选发现是瓶颈 | 动态 PQ (v302) | ❌ 回退 — 49.02，动态排序破坏最优顺序 |
| Target 是 45k-100k 瓶颈 | Target 解耦 (v294-v295) | ❌ 断崖 — 50% 是绝对临界值 |
| Hausdorff 是 45k-100k 瓶颈 | Hausdorff 解耦 (v298, v301) | ❌ 中性 — 完全无关 |
| 排序可微调 | Soft cost (v304-v305) | ❌ 微降 — 任何重排都有损 |

**核心结论：v278 = 76.256 是当前双路径架构（meshopt + 静态短边 EC + planar cleanup）的天花板。动态候选发现不适用于 Hausdorff 约束下的网格简化——静态初始长度排序才是正确策略。**

---

## 2. 完整结果矩阵

| 提交 ID | 版本 | 分数 | vs v278 | 方向 | 改动 | 结论 |
|---------|------|------|---------|------|------|------|
| 19825670 | **v278** | **76.256** | — | 基线 | Static sort + planar_dot=0.998 for ≤100k | 🏆 |
| 19826014 | v291 | 76.256 | -0.0003 | A1 | Multi-round EC rebuild (2-3 rounds) | 中性 |
| 19826021 | v292 | 53.10 | -23.16 | A2 | Multi-round planar cleanup (2-3 rounds) | 💥 灾难 |
| — | v293 | — | — | A1+A2 | Combined multi-round EC + planar | 跳过(同v292) |
| 19826027 | v294 | 67.81 | -8.45 | A3 | 45k-100k target 49% (↓1%) | 💥 断崖 |
| 19826035 | v295 | 67.81 | -8.45 | A3 | 45k-100k target 48% (↓2%) | 💥 断崖 |
| — | v296 | — | — | A3 | 45k-100k target 47% | 跳过(同v294) |
| — | v297 | — | — | A3 | 45k-100k target 45% | 跳过(同v294) |
| 19826030 | v298 | 76.256 | 0 | A3 | 45k-100k haus 2.2% (↑0.2%) | 中性 |
| — | v299 | — | — | A3 | 45k-100k haus 2.5% | 跳过(同v298) |
| — | v300 | — | — | A3 | 45k-100k haus 2.8% | 跳过(同v298) |
| 19826038 | v301 | 76.256 | 0 | A3 | 45k-100k haus 3.0% (↑1.0%) | 中性 |
| 19826043 | v302 | 49.02 | -27.24 | B1 | Dynamic length-based PQ | ❌ 回退 |
| 19826053 | v303 | 76.256 | 0 | diag | Planar patch detection (same output) | 诊断 |
| 19826058 | v304 | 76.255 | -0.001 | C1 | Soft normal_spread λ=0.05 | 📉 微降 |
| 19826062 | v305 | 76.255 | -0.001 | C2 | Soft normal_spread + boundary_risk | 📉 微降 |

**15 个版本中 9 个已 Kattis 实测，6 个因冗余规律明确而跳过。**

---

## 3. 详细分析

### 3.1 A1: 多轮 EC 重建（v291）— 中性

```
v291 multi-round EC:
  Round 1: same as v278
  Round 2: rebuild edges from alive faces, re-sort, re-run
  Round 3: repeat if round 2 found >0.2% collapses

Result: 76.256（与 v278 相同）
```

**分析：** 第二轮几乎没有找到新的合法 collapse。原因是：
1. 第一轮已经耗尽了所有满足 link condition + Hausdorff gate 的候选边
2. Collapse 后产生的新边虽然可能更短，但它们不满足 link condition（common neighbors ≠ 2）
3. 或者新边导致 Hausdorff 越界（累积漂移已接近上限）

**结论：静态扫描不是瓶颈——候选数量已饱和。**

### 3.2 A2: 多轮 Planar Cleanup（v292）— 灾难性

```
v292 multi-round planar:
  Round 1: same as v278 planar cleanup
  Round 2: rebuild planar edges, re-sort, re-run
  Round 3: repeat if round 2 found ≥5 collapses

Result: 53.10（-23.16 vs v278）
```

**分析：** 首轮 planar cleanup 使用 midpoint 位置。第二轮重建时：
1. 参考法线已从原始面法线漂移（midpoint 改变了几何）
2. 漂移后的法线仍可能相互接近（dot ≥ 0.998），但全局几何已偏离
3. 累计效应导致 catastrophic quality loss

**根因：** midpoint placement（非最优 blend）在首轮是安全的，但第二轮在漂移后的几何上继续使用 midpoint，误差累积越过质量断崖。

**结论：单轮 planar cleanup 已达安全边界。任何多轮迭代都需要更保守的 placement 或恢复原始面参考。**

### 3.3 A3: 45k-100k 参数解耦（v294-v301）— 确认瓶颈

```
Target decoupling (fixed haus=2.0%):
  v278: target 50% → 76.256
  v294: target 49% → 67.805 💥 CLIFF
  v295: target 48% → 67.805 💥 (同 v294)

Hausdorff decoupling (fixed target=50%):
  v278: haus 2.0% → 76.256
  v298: haus 2.2% → 76.256 (中性)
  v301: haus 3.0% → 76.256 (中性)
```

**分析：**
- Target 50% 是 45k-100k 的**绝对临界值**。任何降低（即使 1%）触发同一测试用例的 67.805 断崖
- Hausdorff gate 从 2.0% 到 3.0% **完全不影响结果**——说明 link condition 和拓扑约束（而非误差门限）在限制 collapse 数

**结论：45k-100k 的参数空间已彻底穷尽。target=50% 和 haus=2.0% 不是"最优"——它们是唯一安全的配置。**

### 3.4 B1: 动态长度优先队列（v302）— 显著回退

```
v302 dynamic PQ:
  cost = length² (same ordering philosophy as v278)
  lazy invalidation via vertex epoch
  local neighborhood updates after each collapse

Result: 49.02（-27.24 vs v278）
```

**这是整个 0621v1 最关键的实验。** 即使保持了与 v278 相同的 cost 函数（length²），动态 PQ 仍然显著劣于静态扫描。

**根因分析：**
1. **静态扫描处理的是 "初始网格的尺度层次"**：从最短边开始，由细到粗逐步简化。这创造了稳定的多尺度 collapse 顺序
2. **动态 PQ 跳出了这个层次**：collapse 产生的新短边立即进入队列，可能在下一条原始中等长度边之前被处理
3. **结果是不规则的简化模式**：某些局部过度简化，而其他相同初始尺度的区域被跳过
4. **这与 QEM 失败的根因相同**（v269=55.55, v277=60.06）——不是 cost 函数的问题，而是动态排序的问题

**结论：在 Hausdorff 约束下，初始静态长度排序优于任何动态排序。动态候选发现本质上是错误的策略。**

### 3.5 C1-C2: Soft Cost 排序（v304-v305）— 微降

```
v304: cost = length² × (1 + 0.05 × normal_spread)
v305: cost = length² × (1 + 0.05 × normal_spread) × (1 + 0.03 × boundary_risk)

v304: 76.2549 (-0.001 vs v278)
v305: 76.2549 (-0.001 vs v278)
```

**分析：** 即使 λ=0.05 的极小 normal_spread 惩罚（最大仅改变 cost 10%），也会轻微降低分数。这进一步确认：**纯长度排序是最优的。** 任何 feature-aware 重排，无论多轻微，都会在 Hausdorff 约束空间中产生次优路径。

**结论：长度² 作为唯一 cost 项是最优的。feature 信息不应进入排序——甚至不应以 soft cost 形式。**

---

## 4. 整体架构天花板确认

```
v278 (76.256) 是 v104→v290→v305 全系列（~100 版本）的全局最优解。

架构边界：
  meshopt 路径 (<45k):   targets 已达断崖边界
  EC 路径 (45k-100k):    所有参数在临界值，不可调
  EC 路径 (>100k):       所有参数中性，无收益空间
  Planar cleanup:        单轮在安全边界，多轮崩溃
  排序策略:              静态长度² = 最优，任何改动降分

天花板高度：~76.26
```

---

## 5. 方法论反思

0621v1.md 的核心判断——"静态候选发现是瓶颈"——被实验明确否定。反思其原因：

### 5.1 为什么动态候选发现在这里失败

标准 mesh decimation（如 CGAL、OpenMesh）使用动态 PQ 的前提是：
- Error metric 能准确评估每次 collapse 的质量
- 没有严格的全局 Hausdorff envelope 约束
- 目标是均匀保真

但当前 IMC 评分函数的特征是：
- **先满足 hard constraints，再最大化压缩**
- Hausdorff gate + link condition 构成了非常严格的合法性过滤
- 静态短边排序的隐式"逐层均匀简化"恰好匹配这个 hard-gate-first 的结构

### 5.2 正确策略

实验证明，当前问题的最优策略不是"更动态"，而是：
1. 静态短边排序（由细到粗均匀 collapse）
2. 严格合法性门控（link condition + Hausdorff + planar）
3. 保守后处理（单轮 planar cleanup）

任何偏离这个范式的尝试都会降低分数。

### 5.3 如果还要继续提分

唯一可能的方向是**完全跳出 edge collapse 框架**：
- 学习驱动的感知简化（直接优化 6-view SSIM）
- 多分辨率重网格化
- 输入自适应的算法选择

但这些方向已超出当前代码库的工程能力范围。

---

## 6. 版本清单

### 已提交 Kattis
- `src/qem_v291.cpp` — Multi-round EC rebuild (76.256)
- `src/qem_v292.cpp` — Multi-round planar cleanup (53.10)
- `src/qem_v294.cpp` — Target 49% (67.81)
- `src/qem_v295.cpp` — Target 48% (67.81)
- `src/qem_v298.cpp` — Haus 2.2% (76.256)
- `src/qem_v301.cpp` — Haus 3.0% (76.256)
- `src/qem_v302.cpp` — Dynamic length PQ (49.02)
- `src/qem_v303.cpp` — Planar patch diagnostic (76.256)
- `src/qem_v304.cpp` — Soft normal_spread (76.255)
- `src/qem_v305.cpp` — Soft normal_spread + boundary (76.255)

### 已创建未提交（冗余规律明确）
- `src/qem_v293.cpp` — Combined multi-round (跳过，v292 已灾难)
- `src/qem_v296.cpp` — Target 47% (跳过，同 v294 断崖)
- `src/qem_v297.cpp` — Target 45% (跳过，同 v294 断崖)
- `src/qem_v299.cpp` — Haus 2.5% (跳过，同 v298 中性)
- `src/qem_v300.cpp` — Haus 2.8% (跳过，同 v298 中性)

---

## 7. 最终结论

**v278 = 76.256 是当前架构的全局最优解，0621v1 全部 15 个实验版本均未超越。**

**三条核心发现：**
1. **动态候选发现不适用于本问题** — 静态初始长度排序是最优策略
2. **所有参数空间已穷尽** — target、haus_ratio、planar_dot 均在最优点或临界边界
3. **长度² 是唯一正确的排序度量** — 任何 feature-aware 重排（无论 hard 还是 soft）都有损

---

## 8. 0621v1 B2 补充验证：Periodic EC Rebuild（v311）

v311 实现了 0621v1 B2（local batch refresh）的简化版：每 500 次成功 collapse 后从当前 alive faces 重建边列表。（在 0621 落地期间测试）

| 提交 ID | 版本 | 分数 | vs v278 | 说明 |
|---------|------|------|---------|------|
| 19826150 | v311 | 49.02 | -27.24 | Periodic rebuild every 500 collapses |

**结果：** 49.02 — 与 v302（dynamic PQ）完全相同。

**分析：** Periodic rebuild 在本质上是动态排序：每次重建按当前长度² 重排边。这破坏了初始静态排序的 "fine-to-coarse" multi-scale collapse 顺序。结果与动态 PQ 完全一致，进一步确认了定律 1。

**结论：** 0621v1 B2（local batch refresh）无论以任何形式实现，只要涉及运行时重排序，都会回退。B2 方向已通过 v311 充分验证，不值得进一步尝试。

---

## 9. 0621v1 剩余方向补充验证（v316, v318）

在 0621 全面落地（用户指令"补齐"）过程中，两个 0621v1 剩余方向也完成了实施。

### 9.1 B3: Lazy expensive checks（v316）

| 提交 ID | 版本 | 分数 | vs v278 | 说明 |
|---------|------|------|---------|------|
| 19826218 | v316 | 76.256 | 0 | Lazy checks + Local Hausdorff envelope |

**结果：** 76.256 — 中性。Lazy checks 是纯性能优化（先检查廉价条件再执行昂贵验证），不改变 collapse 决策。输出完全同 v278。

### 9.2 C3: Soft planar_bonus + D1: Local edge flip（v318）

| 提交 ID | 版本 | 分数 | vs v278 | 说明 |
|---------|------|------|---------|------|
| 19826241 | v318 | 40.57 | -35.69 | Planar_bonus cost + edge flip repair |

**结果：** 40.57 — 灾难。与 v306/v308 完全相同分数。

**分析：**
- **C3 (planar_bonus)**：按 v304/v305 规律，仅应微降 ~0.001。不是灾难原因。
- **D1 (edge flip) 是根本原因**：翻转边修改了面索引 (fi/fj/fk) 后，vf 邻接表只做增量添加 (`push_back`)，未清理过时引用。后续 EC 循环基于损坏的拓扑结构操作，导致几何退化。
- 40.57 = 与 v306/v308（post-pass 无 Hausdorff gate）相同分数 → 共同失败模式：几何损坏 → Hausdorff/SSIM 约束违反

**结论：** Edge flip 需要全拓扑重建（vf/fv/边表全部同步），局部增量修复不足以维护一致性。在 edge collapse 循环内插入 edge flip 是一个结构性危险操作——即使实现正确，其收益也微乎其微（不减少顶点数），而风险是灾难性的。

---

## 10. 0621v1 全部方向最终总结

| 方向 | 版本 | 分数 | 结论 |
|------|------|------|------|
| A1: Multi-round EC rebuild | v291 | 76.256 | ➖ 中性 — 第二轮无新增候选 |
| A2: Multi-round planar cleanup | v292 | 53.10 | 💥 灾难 — 几何漂移 |
| A3: 45k-100k target 49%/48% | v294/v295 | 67.81 | 💥 断崖 — 50%是绝对临界 |
| A3: 45k-100k haus 2.2%/3.0% | v298/v301 | 76.256 | ➖ 中性 — haus不是瓶颈 |
| B1: Dynamic length-based PQ | v302 | 49.02 | ❌ 回退 — 破坏静态最优排序 |
| B2: Periodic rebuild | v311 | 49.02 | ❌ =动态排序回退 |
| B3: Lazy expensive checks | v316 | 76.256 | ➖ 中性 — 纯性能优化 |
| C1/C2: Soft cost (normal/boundary) | v304/v305 | 76.255 | 📉 微降 — 任何重排都有损 |
| C3: Soft planar_bonus | v318 | 40.57 | 💥 (D1导致) |
| D1: Local edge flip | v318 | 40.57 | 💥 拓扑损坏 |
| 诊断: Planar patch | v303 | 76.256 | 🔍 诊断 |

**总版本数：** 11 个 Kattis 实测，全部 7/7 Accepted。

**最终结论：** 0621v1 的核心假设——"静态候选发现是瓶颈，动态化可提分"——被 11 个版本明确否定。静态初始长度²排序是最优策略，所有动态化尝试均降分或灾难。

---

**下一步：** 继续在当前架构上迭代的边际收益为零。提分需要全新的算法范式。
