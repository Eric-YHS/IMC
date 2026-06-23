# Theoretical Characterization of Optimal Mesh Simplification for IMC 2026 Problem B

> Transcribed verbatim from project discussion on 2026-06-22.

我觉得**可以有一个很清晰的“理论最优解刻画”**，但它大概率不是一个可写成闭式公式的 (M^*)，而是一个**最小复杂度—感知误差 Pareto 前沿**。

最干净的数学刻画是把问题改写成：

$$
\mathcal{S}_n = \{M'\in \mathcal{M}_{\mathrm{valid}}:\ |V'|\le n\}.
$$

然后定义“给定最多 (n) 个顶点时，能达到的最小感知误差”：

$$
\delta(n) = \inf_{M'\in \mathcal{S}_n} D_{\mathrm{perc}}(M,M').
$$

因为 $\mathcal{S}_1\subseteq \mathcal{S}_2\subseteq\cdots$，所以

$$
\delta(1)\ge \delta(2)\ge \cdots \ge 0.
$$

于是理论最优顶点数就是：

$$
n^*(\varepsilon) = \min\{n:\delta(n)\le \varepsilon\}.
$$

最优简化网格可以刻画为：

$$
M^* \in \arg\min_{M'\in\mathcal{S}_{n^*(\varepsilon)}} D_{\mathrm{perc}}(M,M').
$$

并且它满足一个非常清晰的“临界条件”：

$$
\delta(n^*)\le \varepsilon,
\qquad
\delta(n^*-1)>\varepsilon.
$$

这比直接写

$$
\min |V'|\quad \text{s.t. }D_{\mathrm{perc}}\le \varepsilon
$$

更适合理论分析，因为它把问题变成了：**误差曲线 $\delta(n)$ 第一次跌破阈值 $\varepsilon$ 的位置在哪里。**

---

但要注意：你的 $D_{\mathrm{perc}}$ 是有限视角渲染误差，所以它不是网格空间上的真正几何距离，而更像一个**观测伪距离**。也就是说，可能有两个三维网格在真实几何上差异巨大，但在给定相机集合 $\mathcal{C}$ 下渲染结果几乎一样。于是理论最优解本质上不是“最接近原始三维形状的低面数网格”，而是：

$$
\textbf{在给定视角观测下，能骗过渲染误差度量的最小合法三角流形。}
$$

这点很关键。固定视角下，背面、遮挡区域、不可见内部结构，在 $D_{\mathrm{perc}}$ 中几乎没有约束。因此理论最优解可能会牺牲真实几何，只保留视觉上必要的部分。如果允许比较颜色图、深度图、法线图、轮廓图，那么约束会强很多；但只要视角有限，它仍然是一个 view-dependent optimal mesh，而不是 view-independent optimal geometry。

---

如果进一步做局部连续近似，可以把理论最优理解成一种**感知加权的曲率自适应三角剖分**。

假设原始表面足够光滑，简化误差很小，并且先暂时忽略遮挡变化、拓扑变化和材质不连续。那么一个局部曲面片可以近似为二次曲面：

$$
z=f(x,y),
$$

它被一个三角平面近似时，主要误差来自 Hessian 或第二基本形式，也就是局部曲率。若再考虑渲染视角、法线、颜色、纹理、轮廓等因素，可以把误差近似写成：

$$
D_{\mathrm{perc}}(M,M')
\approx
\int_{S} w(x)\,E_{\mathrm{geom}}(x,M')\,dA
+
\int_{\partial_{\mathrm{sil}} S} w_{\mathrm{sil}}(x)\,E_{\mathrm{sil}}(x,M')\,ds.
$$

其中 $w(x)$ 是感知权重，取决于：

$$
w(x)
\approx
\sum_{c\in\mathcal C}
\mathbf{1}_{x\text{ visible in }c}
\cdot
\text{screen-scale}(x,c)
\cdot
\text{feature-sensitivity}(x,c).
$$

所以从近似理论角度看，最优简化网格会把三角形密度集中在：

$$
\text{高曲率区域}
\quad+\quad
\text{多视角可见区域}
\quad+\quad
\text{轮廓边界区域}
\quad+\quad
\text{法线/纹理/颜色变化剧烈区域}
\quad+\quad
\text{屏幕投影占比大的区域}.
$$

不可见、低曲率、材质平滑、屏幕占比小的区域，则可以被激进简化。

因此一个更有解释力的理论说法是：

$$
\boxed{
\text{理论最优简化网格是对原表面的“感知误差密度”等误差分配的最小三角剖分。}
}
$$

也就是说，它不是均匀降采样，而是让每个保留下来的顶点都贡献尽可能大的“感知误差降低量”。

---

不过，这个问题一般情况下很难有可计算的精确解。原因是它同时包含：

1. **离散拓扑选择**：选多少顶点、怎样连边、怎样构成面片；
2. **连续几何优化**：每个顶点坐标在哪里；
3. **属性优化**：颜色、纹理、法线、材质如何转移；
4. **可见性非光滑性**：一个微小几何变化可能改变遮挡关系或轮廓；
5. **流形合法性约束**：不能自交、不能退化、不能产生非法拓扑；
6. **感知误差非凸性**：多视角渲染误差通常不是凸函数。

已有经典网格简化方法，比如 Garland 和 Heckbert 的 Quadric Error Metrics，本质上是通过局部 vertex-pair contraction 和 quadric 矩阵维护几何误差近似，追求高质量近似，而不是求全局理论最优。Cohen 等人的 simplification envelopes 则强调在给定 $\varepsilon$ 约束下做有保证的简化，例如保持 genus、防止自交、保留 sharp features，但这也是一种带保证的构造方法，不等于给出全局最优闭式解。甚至在更简单的二维 polyline simplification 问题中，基于 Hausdorff 距离求最优简化都可以是 NP-hard；你的三维、多视角、带属性、带流形约束版本只会更复杂。

---

所以我会这样总结你的问题：

$$
\boxed{
\text{理论最优解可以清晰定义，但通常只能通过误差—复杂度前沿刻画，而不是通过显式公式刻画。}
}
$$

最标准的理论刻画就是：

$$
\delta(n)=
\inf_{M'\in\mathcal M_{\mathrm{valid}},\ |V'|\le n}
D_{\mathrm{perc}}(M,M'),
$$

$$
n^*(\varepsilon)=
\min\{n:\delta(n)\le \varepsilon\},
$$

$$
M^*
\in
\arg\min_{M'\in\mathcal M_{\mathrm{valid}},\ |V'|\le n^*(\varepsilon)}
D_{\mathrm{perc}}(M,M').
$$

这给出了一个非常清晰的数学定义。

但如果你想进一步追求“可分析的理论结构”，建议把问题分成两个层次：

第一层是**全局定义**：

$$
M^*
\text{ 是感知误差约束下的最小顶点数合法流形网格。}
$$

第二层是**局部近似理论**：

$$
\text{在小误差、固定拓扑、固定可见性条件下，最优顶点分布由感知加权曲率/纹理/轮廓复杂度决定。}
$$

也就是：

$$
\rho^*(x)
\propto
\text{local visual complexity}(x),
$$

其中 $\rho^*(x)$ 表示局部三角形或顶点密度。

这大概就是这个问题最自然、最数学化的理论最优解刻画。

---

## References

1. Garland M. and Heckbert P., [Surface Simplification Using Quadric Error Metrics](https://www.cs.cmu.edu/~./garland/Papers/quadrics.pdf), Carnegie Mellon University.
2. Cohen J. et al., [Simplification Envelopes](https://gamma.cs.unc.edu/ENVELOPES/), University of North Carolina at Chapel Hill.
