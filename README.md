# Erdős #982 · 凸多边形的顶点距离数

**Puniru · Version 1 · December 2026**　[English summary](#english-summary)

严格凸位置的 $n$ 个平面点中，是否总有一个顶点到其他点的不同距离数至少为 $\lfloor n/2\rfloor$？正 $n$ 边形说明这个目标值已经最优。这里给出四组部分结果，并单列一份关于充分大阶的工作稿。**一般情形仍未在这里解决。**

设 $P$ 是这样的点集，每个点都是凸包的顶点。记 $d_p$ 为 $p$ 到其余顶点的不同正欧氏距离数，$b(P)=\max_{p\in P}d_p$，$S(P)=\sum_{p\in P}d_p$，$f(n)=\min_P b(P)$。原问题问 $f(n)$ 是否总等于 $\lfloor n/2\rfloor$。Fishburn 的距离和猜想要求 $S(P)\ge\binom n2$。

## 三项主要结果

| 结论 | 适用范围与内容 | 英文研究笔记 |
|---|---|---|
| **通用下界** | $n\ge6$ 时，$b(P)>0.41n-1$，即 $f(n)\ge\lfloor41n/100\rfloor$。同一篇另证下述平均值界。 | [PDF](01-General-Bounds/GeneralBounds.pdf) · [TeX](01-General-Bounds/GeneralBounds.tex) |
| **任意两同心圆** | 对所有 $n\ge3$，若点集包含于两个同心圆之并，则 $b(P)\ge\lfloor n/2\rfloor$。没有等角、交替或半径比的要求。结论针对最大值。 | [PDF](02-Concentric-Circles/ConcentricCircles.pdf) · [TeX](02-Concentric-Circles/ConcentricCircles.tex) |
| **18 至 21 阶** | $f(18)=f(19)=9$，$f(20)=f(21)=10$。18、20 阶用计算机辅助证明，奇数阶由删点得到。 | [PDF](03-Orders-18-to-21/FiniteOrders.pdf) · [TeX](03-Orders-18-to-21/FiniteOrders.tex) · [证书复现](certificates/REPRODUCE.md) |

**全体顶点的平均值**也有独立下界。对 $n\ge6$，

$$
\frac{S(P)}{n}\ge\frac{13n}{32}-\frac18+\frac{\sigma_n}{32n},
\qquad
(\sigma_0,\sigma_1,\sigma_2,\sigma_3)=(0,-1,4,-1),
\qquad
\sigma_{n+4}=\sigma_n.
$$

最大值的 $0.41$ 系数只保证至少一个顶点达到相应下界。平均值界控制所有顶点的总贡献。

## 另外三种充分条件

以下各项均可单独推出 $b(P)\ge\lfloor n/2\rfloor$。

- **闭圆盘计数。** 记 $N_p(r)$ 为到 $p$ 的距离不超过 $r$ 的点数，包含 $p$ 自身。如果对所有顶点 $p,q$ 和每个共同半径 $r\ge0$ 都有 $\lvert N_p(r)-N_q(r)\rvert\le3$，则结论成立。[PDF](04-Special-Cases/DiskCounts.pdf) · [TeX](04-Special-Cases/DiskCounts.tex)
- **有理距离比。** 任意两条正距离的比均为有理数时，$S(P)\ge\binom n2$。偶数阶还满足 $S(P)\ge\binom n2+\lceil n/4\rceil$。这两个和式界只需无三点共线。严格凸位置且 $n\ge5$ 为奇数时，$b(P)\ge(n+1)/2$。有理性假设作用于长度本身。[PDF](04-Special-Cases/RationalLengths.pdf) · [TeX](04-Special-Cases/RationalLengths.tex)
- **旋转与近旋转。** 存在阶为 $k$ 的旋转 $R$，使 $k\ge1043$ 且 $RP=P$，或者 $k\ge2003$ 且 $\frac1k\sum_{j=0}^{k-1}\lvert P\setminus R^jP\rvert\le n/50000$。文中同时给出相应假设下的等号分类。[PDF](04-Special-Cases/Rotations.pdf) · [TeX](04-Special-Cases/Rotations.tex)

## 充分大阶工作稿 · 征求独立核查

[工作稿 PDF](05-Large-Orders-Working-Paper/LargeOrders.pdf) · [TeX](05-Large-Orders-Working-Paper/LargeOrders.tex) · [审读指南与依赖关系](05-Large-Orders-Working-Paper/REVIEW.md)

工作稿第 2 章给出 $f(n)/n\to1/2$ 的论证。第 3–7 章从等距配对的缺损足够小出发，推出点集的结构。合并两部分后，稿件提出在严格门槛

$$
n>10^{523506016}
$$

之上同时有 $b(P)\ge\lfloor n/2\rfloor$ 和 $S(P)\ge\binom n2$，并分别刻画取等情形。**各组成部分有范围不同的内部核查，最终合稿及新门槛仍待独立通读。** 该门槛以下的有限范围没有完成穷举。前述四组笔记均不依赖这份工作稿。

## 有限阶证书与复现

18 阶的 7 份 LRAT 反驳共 1,456,489 个添加步骤。只有 $(6,6,6)$ 使用三条支撑边的弱排序。20 阶从 468 个有序型归并到 84 个规范型，使用 18 份反驳，共 13,999,814 个 RUP 添加步骤。两套 20 阶检查器共享几何编码，分别重放相同的逻辑证明。几何推导和程序的对应关系见有限阶稿的正文和四个附录。

**复核进度。** 20 阶原始生成日志和另一套检查器的审计日志各记录了 18/18 份通过。公开版重新生成了 25 份输入公式，SHA-256 全部吻合。18 阶在本机重放通过 7/7 份。20 阶两套程序在本机分别通过 13/18 和 11/18 份后主动停止复测，其中 11 份重合。中断时尚未完成的检查不计入通过数。详见[逐例复核记录](certificates/local_validation.json)。

仓库内含生成程序、检查器和[每例参数及散列](certificates/cases.json)。完整重放另需 `order18-lrat.tar.xz` 和 `order20-brup.zip` 两个发布附件，合计 678,764,140 字节。附件保留压缩格式。请按[复现说明](certificates/REPRODUCE.md)指定目录。只核对覆盖情况和执行三个算术脚本时无需大附件。

~~~sh
python -B certificates/verify.py --coverage
python -B 01-General-Bounds/check_bounds.py
python -B 04-Special-Cases/check_rotations.py
python -B 05-Large-Orders-Working-Paper/check_constants.py
~~~

使用 Python 3.11 或更新版本并保留断言。证书重放还需 C++17 编译器。每篇 TeX 都自带书目，可单独编译，例如在源文件所在目录运行 `tectonic GeneralBounds.tex`。根目录的 [SHA256SUMS](SHA256SUMS) 记录仓库文件字节，`.gitattributes` 保留检出时的换行格式。

## 已有工作与审查范围

- [Nivasch、Pach、Pinchasi 和 Zerbib](https://arxiv.org/abs/1207.1266)给出的通用最大值下界系数为 $13/36+1/22701$。[Kominers](https://scottkom.com/assets/articles/Kominers_Distinct_Distances_from_a_Vertex.pdf)进一步给出 $13/36+3/5270$。距离和问题可见 [Fishburn 的章节](https://doi.org/10.1007/978-1-4614-7258-2_30)。
- 小阶工作包括 [Paulee314 的计算](https://github.com/Paulee314/erdos982)及 [Quantavane 至 13 阶的形式化](https://quantavane.com/achievements/theorems/erdos-problem-982-for-every-n-up-to-13/)。[Chen 的 14–17 阶预印本](https://aixiv.online/abs/2612.02227)已使用最小包围圆、三圆帽、局部距离秩和 LRAT 证书。本文只陈述 18–21 阶四个确值。
- [Plasma AI 的枚举](https://erdosproblems.ai/wiki/research/leads/concentric_polygon_census/census)考察半步错开的两个正多边形。此处两同心圆结论允许任意角位置。[Wu 和 Peng](https://hexagonmath.org/pdf/2612.00264v1)给出有理坐标点集的平均值界。有理距离比笔记引用其奇偶划分论证，并处理归一化后坐标可以含无理数的情形。

AI 工具参与了数学探索、写作、程序实现和内部核查。项目内复核只覆盖所审版本与相应环节。这里没有声称全球首次、外部同行评审或 Lean 形式化验证。欢迎指出错误、遗漏的先行文献和需要补充的证明细节。

## English summary

For a set of $n$ points in strictly convex position, let $b$ be the largest number of distinct positive distances from one vertex, and $f(n)$ its minimum over such sets. The first note proves $b\ge\lfloor41n/100\rfloor$ for $n\ge6$ and a separate mean bound with coefficient $13/32$. The second proves $b\ge\lfloor n/2\rfloor$ on the union of any two concentric circles. The third gives the sharp values $9,9,10,10$ at orders $18,19,20,21$. Three further notes cover closed-disk counts, rational ratios of lengths and high-order rotations with or without a small average defect.

The [finite replay guide](certificates/REPRODUCE.md) explains the two external proof archives. A separate [working paper](05-Large-Orders-Working-Paper/REVIEW.md) proposes an asymptotic result, a sufficiently-large-order theorem and equality classifications. It still needs independent review as a whole. The general conjecture remains unresolved here. AI tools assisted the work. No external peer review or formal verification is claimed.
