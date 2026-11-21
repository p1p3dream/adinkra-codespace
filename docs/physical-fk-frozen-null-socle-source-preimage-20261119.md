# What the frozen source actually reaches in the flat null matter kernel

19 November 2026. The [complete null target calculation](physical-fk-frozen-null-flat-matter-kernel-20261119.md) classifies flat strict matter potentials before imposing the source map. The present test computes the **actual frozen source preimage on the radical socle** at the same reference null momentum, with the literal metric, strict $A_3$ and derived gravitino and with neither hook. It uses one minimal active Clifford column of dimension 256. No change is made to the 77-column ansatz.

## Exact source quotient on the socle

At radical degree 16, the earlier literal matter calculation says $A_3$ is flat for the two curls exactly when $A_3=p\wedge C$ for a purely transverse two-form $C$. The $p\wedge n\wedge b$ sector is not flat there. The ordinary metric gradient has a unique source vector-gauge representative, which can be subtracted without leaving the socle or changing $A_3$. After subtracting it, $h=0$; the exact metric trace isolates and sets the scalar $\Psi$ to zero. The remaining source consists of the full typed frame.

The literal coefficient replay uses all four source boost blocks:

| Frame boost | Source dimension on the active column | Rank of $(h,\text{flat }A_3\text{ constraints})$ | Rank of $(h,A_3)$ |
|---:|---:|---:|---:|
| -3 | 4,096 | 4,096 | 4,096 |
| -1 | 36,864 | 11,070 | 19,332 |
| 1 | 36,864 | 2,304 | 2,304 |
| 3 | 4,096 | 256 | 256 |

The metric blocks lie in disjoint output weights, checked on the literal coefficients. The weight -3 produces only transverse or double-null $A_3$ rows, all constrained by flatness. The weight -1 produces only $p\wedge C$. The two positive weights have zero strict $A_3$ on the socle. Thus different weights cannot cancel either of the relevant conditions.

The corresponding [rank receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-socle-source-preimage.json) builds the frame in the matched raw gamma-traceless chart, replays the forty-five-thousand-term literal matter plan and the independently checked Eq. (25) frame columns, and splits the resulting Fock matrices into 16 orthogonal XOR/parity sectors in each weight. Two primes give rank lower bounds; independent exact integer kernel lifts produce matching upper bounds on nonsaturated blocks.

Subtracting the ranks gives **8,262 reachable flat three-form directions** out of the **9,216** available on the target socle. Thus **954 target directions are not reachable from a source confined to the socle**. This is not a claim about sources with lower radical dependence. The sum of the kernel dimensions in the third column gives **64,194** ordinary curvature-invisible source directions modulo the known vector gauge image. Of those, 55,932 are already invisible to both literal potentials; the remaining 8,262 have nonzero but flat strict matter potentials. Before quotienting, the full socle curvature kernel has dimension 67,010, including the 2,816 independent vector gauge directions. The source dimension including the scale is 82,176.

## Explicit two-entry source witness

The [source quotient receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-socle-source-quotient.json) contains a two-entry source producing a nonzero flat $A_3$. The [independent uncollected-word replay](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-socle-source-witness-replay.json) executes the original 97,568 ordered word actions on that source. It reproduces all 24 nonzero $A_3$ coefficients and verifies zero literal metric and zero four-form and Rarita curls. This witness is not a vector gauge, since those preserve $A_3$ itself. It uses the top radical volume, not an undressed independent two-form parameter. The polynomial all-orders obstruction and the absence of the lowest ordinary gauge generators are unchanged.

## The missing socle directions become reachable with lower source dependence

The 954-direction deficit above is specific to sources *confined to* the radical socle. It disappears if the source is allowed to use lower radical degrees. In total boost-dilation grade 31, the $H_{+3}$ frame at radical degree 14 reaches **all 9,216** flat top-degree matter potentials. This uses two radical derivatives in the literal three-form operation.

To see it, use the oriented complements of two radical labels as independent input coefficients. The relevant three-form term has two radical derivatives and one active derivative. Its formal coefficient map has 1,920 input registers, one for each pair of omitted radical labels and one of the 16 frame coordinates, and 576 output registers, one for each of the 36 transverse two-form coordinates and one of the 16 active derivative labels. The [full weighted-source receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-full-source-high-grades.json) gives rank 576 at both primes. This proves full rank over the rationals without a kernel upper bound. The two radical derivatives select the omitted pair and give the top volume, up to its chosen orientation. Formal surjectivity permits prescribing any transverse coefficient with just one active derivative, which is invertible on the active Clifford column. Thus every desired top $p\wedge C$ is attained.

The metric of these $H_{+3}$ entries is a pure vector gradient, supported only in the appropriate longitudinal weights at radical degrees 14 and 15. Subtracting the known vector gauge sets it to zero without changing $A_3$. This proves surjectivity from the actual zero-metric source on this grade. The [explicit rational two-radical lift](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g31-source-flat-matter-witness.json) independently normal-orders more than one million original word actions. It produces only $(e^0+e^1)\wedge e^2\wedge e^3$ on one top Fock state, with zero four-form and Rarita curvatures, and verifies that the literal metric is a gradient.

## Exact highest total grades of the full source

These grades include *all* possible source radical degrees at the given total grade, not only source entries in the socle. An independent weighted replay verifies that the literal metric shift is $+1$ and the literal $A_3$ shift is $+3$ in the normalization of the four frame boosts $-3,-1,1,3$, with scalar weight $-1$. Each radical insertion raises radical degree by one. The two curls see no matter at grades 33 and 35 because the highest possible three-form target grade is 34. At grade 31 the matter output is necessarily a top $p\wedge C$ and hence flat. The only curvature constraint there is the transverse weight-zero metric at radical degree 16. The formal $H_{+1}$ metric with one omitted radical index has rank 45 of 45; this lifts to every active Fock coefficient.

| Total source grade | Source dimension | Ordinary curvature rank | Kernel modulo vector gauge | Flat matter directions reached |
|---:|---:|---:|---:|---:|
| 31 | 1,118,464 | 11,520 | 1,039,104 | 9,216 |
| 33 | 102,400 | 0 | 96,000 | 0 |
| 35 | 4,096 | 0 | 3,840 | 0 |

The dimension invisible to both literal potentials, after fixing the metric gradient, is consequently 1,029,888 in grade 31. In grades 33 and 35 it is the entire displayed quotient. Grade 29 and the lower full-source grades are not classified by this calculation. The result supplies dressed null representatives, not a polynomial source lift of either independent ordinary matter gauge arrow.
