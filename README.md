# Finite tents for MTP₂ log-concave density estimation
# 正依赖对数凹密度估计的帐篷函数猜想 · 第 13 题

**English working paper v0.3.0 · 英文研究工作稿第三版 · 2026-12-02**

Does every existing log-concave MTP₂ maximum likelihood estimator have a finite piecewise-affine log-density on its support? The knots may lie outside the sample. This working paper proves finite representation for the sample families below and gives counterexamples to stronger proposed rules for selecting the subdivision. The unrestricted conjecture remains open.

给定有限样本，同时要求概率密度对数凹、满足多元全正二阶条件（MTP₂）。只要极大似然估计存在，其对数在支撑上是否总能由有限个仿射片表示？折点可以出现在观测点以外。本文证明了以下几类样本的有限表示，并给出了针对特定细分规则的反例。一般猜想仍然开放。

[English paper / 英文论文 PDF](tent-functions.pdf) · [LaTeX proofs / 证明源码](paper/tent-functions.tex) · [Verification / 复算程序](verification/) · [PDF and complete archive / 发布附件与完整材料包](https://github.com/Yolanda101/mtp2-logconcave-tent-conjecture/releases/tag/v0.3.0)

## Results in this version / 本版结果

| Setting / 情形 | Result / 结论 |
| --- | --- |
| Order simplex in any dimension / 任意维有序单纯形 | Observe every vertex and one extra point on an edge incident to either end vertex. Every positive weight vector has an exact finite fit. On the long diagonal edge, at most $d+1$ affine regions suffice. / 观测全部顶点，并在与任一端点相接的一条边上增加一个观测点，对任意正权重均可精确求解。新增点在长对角边上时，至多需要 $d+1$ 片。 |
| Two-parameter five-site family / 二参数三维五点构型 | For every $1<s<r$, the sharp upper bound is five regions. A relatively open set of weights attains it and includes rational weights. For each shape the same nine lattice nodes certify the exact optimal likelihood for every positive weight vector. / 固定形状参数后，一组九个格点适用于所有正权重。五片上界可以达到，包括由整数观测次数实现的样本。 |
| Candidate fits / 候选细分的验证 | A finite certificate combines triangulation moments with active lattice and concavity inequalities. It is sufficient for global optimality and becomes necessary under the stated cellwise tidiness condition. / 可将三角剖分的矩与取等的格不等式、凹性不等式合成最优性证书。论文给出了它成为必要条件的情形。 |
| Forest interactions / 森林结构的相互作用 | On a box, if mixed rectangular differences vanish for all nonedges of a forest, an exact interpolant exists on a finite subdivision determined by the sample, box and forest. / 盒状支撑上，若森林中非相邻坐标的混合矩形差恒为零，样本、盒子和森林便足以确定一个适用的有限细分。 |
| Concentration at an interior observation / 内部观测点高度集中 | After rescaling by the total vertex mass, the fitted densities converge in total variation to a unique homogeneous log-profile model. Two orthant restrictions and explicit gluing inequalities characterize the limiting class. / 当内部观测权重趋于一，按顶点总权重缩放后，拟合密度以全变差收敛至极限。极限对数密度具有一次齐次性，可由两个正交象限上的限制刻画。 |

## Earlier results retained / 前两版保留的结果

- On the boundary subfamily $s=1$, at most four affine pieces suffice. A 12-observation sample attains four. A 60-observation sample with multiplicities $(19,1,19,17,4)$ instead has a single fold at $x=2y$. The paper gives certified natural parameters for this fit. / 原一参数子族的四片上界由 12 次观测达到。另一组 60 次观测的估计量只有一道折面，其参数有严格误差界。
- For general full-dimensional data, finite convex relaxations bound the unrestricted optimal likelihood with a deterministic approximation error. The paper also treats block factorization, pairwise interactions, and failure of pointwise least interpolation. / 对一般满维样本，有限凸优化给出最优似然的上下界和确定性逼近误差。另附分块分解、成对相互作用以及逐点最小插值失效的证明。

Conjecture numbers (3.5, 5.5 and 5.6) refer to arXiv version 3 of Robeva, Sturmfels, Tran and Uhler. For 5.6, the discrete-height interpretation uses their Definition 3.1 and inequality (3.1). The original work proves finite representation in two dimensions and on binary grids. / 原文编号均按 arXiv 第三版。对 5.6 的讨论采用定义 3.1 和式 (3.1) 中的离散高度约束。原作者已证明二维与二元网格情形。[Original article / 原始文献](https://arxiv.org/abs/1806.10120v3)

## Reproduction / 复核

From the repository root, run the standard-library Python programs and compare the output with the saved transcript. The general results are proved analytically in the paper. / 在仓库根目录执行以下命令，输出可与随附记录逐项对照。一般参数下的结论见论文的解析证明。[Verification transcript / 复算记录](verification/results.txt)

```sh
for program in verification/*.py
do
  python3 "$program" || exit 1
done
```

Build the English paper with pdfLaTeX and latexmk. / 用以下命令编译英文论文。

```sh
cd paper
latexmk -pdf -interaction=nonstopmode -halt-on-error tent-functions.tex
```
