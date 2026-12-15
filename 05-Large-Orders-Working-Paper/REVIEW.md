# Pinned distances in large convex polygons

**Working paper for independent review** · [Manuscript](LargeOrders.pdf) · [Standalone TeX](LargeOrders.tex) · [Arithmetic checks](check_constants.py)

This manuscript contains a proposed proof for sufficiently large orders. It is independent of the finite refutations and of the other notes in this repository. The components have received internal checks of different kinds. The complete manuscript, including the final numerical substitution, still needs an independent reading. There has been no external peer review or verification in a proof assistant.

## Statements that can be assessed separately

For a strictly convex set of $n$ points, let $S$ denote the sum of the numbers of distinct positive distances at its vertices, $b$ their maximum and $f(n)$ the minimum possible $b$. A layer at a vertex consists of all targets at a given positive distance from it.

1. **Multiple layers.** Theorem 2.1 bounds the total size of the layers with at least three targets by $5\cdot 10^{502000000/192018} n^{2-1/192018}$. Corollary 2.2 gives $f(n)/n\to1/2$ using this bound alone.
2. **Inverse theorem.** Theorem 1.2 starts from disjoint equal-distance pairs at each pin. When $n\ge10^{1200}$ and the defect, including all self-positions, is at most $10^{-110}$, it gives a template close to the point set. It also gives the inequalities and equality cases under these assumptions. Chapters 3–7 supply its proof independently of the multiple-layer estimate.
3. **Large orders.** Theorem 1.1 combines those two arguments. For $n>10^{523506016}$ it gives $S\ge\binom n2$ and $b\ge\lfloor n/2\rfloor$ with separate equality lists. If $n$ is odd, equality in either bound characterizes the regular polygon. For even $n$, the sum and maximum have different equality cases. See the exact lists and the strict convexity requirement on printed page 1.

The inequality on $n$ is strict. Section 1.4 gives a decision problem for each remaining order in the maximum question. The finite range is far beyond direct enumeration. This repository does not claim that all its instances have been checked.

## Suggested order of review

These references use the printed page numbers. The title and contents precede page 1.

| Chapter | Pages | Argument to examine | Scope of the earlier internal checks |
|---|---:|---|---|
| 1 | 1–3 | Layer conventions, both directions of equality, the defect bound, cutoff and remaining finite systems | The contributor assembling the manuscript checked the final substitution. A separate review of an earlier reduction covered a different exponent. |
| 7 | 45–48 | Direct counts for a set at symmetric difference at most $h/12$ from a template of order $h$ | A separate review covered the final edit argument and its algebra. Some estimates were also developed by a contributor during an earlier check. |
| 5 and 6 | 37–44 | Circle incidence bound, mixed pairs, approximate reflections, and production of a template | The incidence theorem used here and the subsequent three-pin argument received separate checks. |
| 3 and 4 | 24–36 | From global defect to a protected interval, then to many vertices on a circle | The interval construction received a separate check. Two checks covered the corrected local circle argument. |
| 2 | 4–23 | The multiple-layer estimate, especially equation (2.2) | A reviewer checked the changes to the final component version. A second reader examined that version throughout and had contributed to some of the earlier arguments. |

Theorem 3.2 supplies the interval required by Theorem 4.1. Its conclusion gives a circle containing at least $10^{-18}n$ points. Theorems 5.1 and 6.2 and the group argument of Lemma 6.3 enter Theorem 6.4. Applying Theorem 6.4 to that circle, followed by Theorem 7.1, gives the inverse theorem. The proof of Theorem 1.1 then uses equation (2.2) and a layer count. The backwards reference to Chapter 1 in Chapter 2 describes an application.

## Where the exponent comes from

For each layer of size $g\ge3$, choose $\lfloor g/3\rfloor$ disjoint triples, ordered once per triple. Write $M$ for their total number and $L_3$ for the sum of these layer sizes. Then $L_3\le5M$. Equation (2.2) gives

$$
 M\ge\delta n^2\quad\Longrightarrow\quad
 n\le10^{502000000}\delta^{-192018}.
$$

Setting $\delta=10^{-112}$ gives the exponent $502000000+192018\cdot112=523506016$. Above this cutoff, $M<\delta n^2$. For $S\le n^2/2$, pairing only layers of size two gives defect at most $2/n+2L_3/n^2<10^{-110}$. The inverse theorem then applies. For $S>n^2/2$ both bounds are strict by averaging.

Run the following from this directory with Python 3.11 or newer.

~~~sh
python -B check_constants.py
~~~

The script checks 55 statements involving exact integers, rational margins, polynomial identities and selected parameters in the TeX. It computes the exponent alone. These tests presuppose the geometric and analytic estimates in the manuscript.

## Questions for a reader

- **Sections 2.3 and 2.6–2.7.** Does each identity pass from the smooth patch to the given sample on the same irreducible variety, even if the sample is singular? Check that witnesses for different records may differ, that all projections are recomputed after a cut, and that the bounds for dimension drops and density losses are counted separately.
- **Sections 2.4–2.6.** Check both coordinate orders in the grid argument and the removal of the projections of the bad locus. For the two-dimensional pin space, distinguish a change of label from variation in the argument. Check bilinear complexification, the choice of a real pin and the local root count on a common smooth curve.
- **Chapters 3–4.** Check the annular loss when partners lie outside the restricted set, the count of missing positions including each pin, the global order of partners and the existence of true samples on each progression. Review the handling of frequency coincidences.
- **Chapters 5–6.** Separate the exceptional parameter pairs from the exceptional fibres. Check when the circle centre is first known to be interior, and where disjointness of the mixed matches is used.
- **Chapter 7.** Distinguish the orbit order $h$, the template size $|V|$ and the edit distance $|P\triangle V|$. Check the small edit distances 1, 2 and 3 separately. For two orbits, verify the two radius equations in the sum case and the strict inequality on the radius ratio. The one-edit alternatives concern only the maximum at even order.
