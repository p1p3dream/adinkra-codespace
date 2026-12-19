# Complete ordinary curvature rank of the frozen null source at grade 29

19 November 2026. This continues the [three highest total grades](physical-fk-frozen-null-socle-source-preimage-20261119.md#exact-highest-total-grades-of-the-full-source) at the pinned null momentum $p=e^0+e^1$. The domain is the entire frozen $H_{320}\oplus\Psi$ at grade 29, not the socle-restricted frame or a physical invariant trial. The operator is the ordinary $(\mathsf R,G_4,R_\psi)$ with the strict derived gravitino and with neither hook. Counts use a minimal active Clifford column of dimension 256.

## All constraints in this grade

The frame boost weights $+3,+1,-1,-3$ have radical degrees 13, 14, 15 and 16, respectively. The scalar has degree 15. The verified shifts are $+1$ for $h$ and $+3$ for $A_3$ in total grade.

The metric has just two independent gauge-quotient outputs:
- the 45 spatial symmetric metric entries at radical degree 15;
- the nine $n$-transverse entries at degree 16.

Here $n=(-e^0+e^1)/2$ and $p\cdot n=1$. The $p$-longitudinal components are ordinary metric gradients. There is no degree-17 $n^2$ output. These two packets give a maximum of 729 row coordinates per active coefficient. The [literal triangular metric replay](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g29-metric-triangular.json) shows that both are jointly surjective: $H_{-1}$ with one radical derivative covers the nine $n$-transverse rows, then $H_{+1}$ with one radical derivative covers the 720 spatial metric rows without changing the former. Both finite transverse-derivative matrices have full row rank at two primes before multiplication on the active column.

For the matter, the literal $A_3$ has only
$$
A_3=T_{16}+p\wedge n\wedge b_{16}+p\wedge C_{15},
$$
where $T$ is a transverse three-form, $b$ a transverse one-form and $C$ a transverse two-form. The ordinary four-form vanishes exactly when $T_{16}=0$. On that subspace the [exact flat-matter equations](physical-fk-frozen-null-flat-matter-kernel-20261119.md#exact-reduction-at-every-radical-degree) leave just the transverse active spinor-one-form residual
$$
U_{16}=P T_9(\nabla C_{15})+(I-W_9T_9)\nabla_A b_{16},\qquad P=\slashed p .
$$
The radical derivative of $b_{16}$ vanishes. Once $T=0$, vanishing of this $U$ is precisely vanishing of the ordinary derived Rarita curl. The two closed-matter equations therefore reduce the curvature rank test to the stack $(T_{16},U_{16})$, with $84+144=228$ independent possible rows per active coefficient. This is a kernel equivalence; it does not replace the literal Rarita output by $U$ on arbitrary $T\ne0$.

## Why the formal rank shortfall is not a curvature obstruction

On the high frame $H_{+3}$ with radical degree 13, the literal metric has only longitudinal gradient entries. This packet can therefore change matter curvatures without changing either independent metric packet. Its 8,960 formal input coefficients are the 16 frame coordinates times the 560 triples of omitted radical labels. The top $T$ row uses three radical derivatives. The top $U$ row uses three radical derivatives and one active derivative. Independent orientation of each three-label complement identifies these outputs with the top radical volume.

The [formal matter bank](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g29-high-head-formal.json) has 2,388 rows, since it retains all 16 possible active derivative labels on each of the 144 $U$ coordinates. Its rank lower bound is 2,294, not its full number of formal rows. This is not the relevant matter rank: the 16 derivatives act on one common active Clifford column.

The [actual Clifford composition](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g29-high-head-actual.json) checks that distinction directly. At each prime it computes and verifies the 94-dimensional left nullspace of the formal bank. A left annihilator of the actual matter map would have to land in this left nullspace tensored with the active column, with its formal derivative entries constrained by
$$
y_{U,d}=q_d^{\mathsf T}q_0^{\mathsf T}y_{U,0}.
$$
This follows because the actual evaluation sums the 16 normalized active operators $q_d$ and $q_0^2=1$. The exact XOR, occupation parity and Gaussian phase tags split this problem into 16 systems of 1,504 columns. The checked relations already have full column rank in every system, at both primes. Therefore the actual map onto $(T,U)$ has rank **58,368 of 58,368** over characteristic zero. No formal deficit survives the common Clifford action. The same check preserves a prescribed metric curvature, since the high frame contributes only a gradient to the metric.

## Exact source counts

Choose the metric output using the two triangular packet lifts, then use the high frame to correct both matter outputs without changing that metric. The ordinary curvature rank is exactly $(729+228)\cdot256=244{,}992$. The independent gradient injection counts the vector gauge: in the metric at total grade 30 its $p^2$, $p$-transverse and $pn$ packets have radical degrees 13, 14 and 15. This contributes $(560+9\cdot120+16)\cdot256=423{,}936$ independent directions.

| Grade-29 quantity | Dimension |
|---|---:|
| Full typed frame and scalar source | 7,315,456 |
| Ordinary curvature rank | 244,992 |
| Ordinary curvature kernel | 7,070,464 |
| Known vector gauge image | 423,936 |
| Curvature kernel modulo those vector gauges | 6,646,528 |

The [complete receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-grade29-complete-ordinary-kernel.json) binds the literal support checks, both metric minors and both active-module matter confirmations. These are counts of source operators, not propagating polarizations. They do not compute the finer rank of the *literal* potential map on this grade, prove the independent off-shell gauge arrows, or alter the exact rank-76 verdict in the fixed 77-column family.

## Next lower grade: metric half already exact

At grade 27 the three independent metric packets are $n^2$ at radical degree 16, $n$-transverse at degree 15, and transverse symmetric at degree 14. The [grade-27 triangular metric receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g27-metric-triangular.json) proves all three onto, with formal ranks 1, 144 and 5,400 at both primes. Choose the $n^2$ packet via $H_{-3}$ first, then $n$-transverse via $H_{-1}$, then the spatial metric via $H_{+1}$. Each frame changes only its assigned packet and lower-radical metric packets. The resulting exact metric curvature rank on the minimal column is **1,419,520**.

The grade-27 matter target can also be stated sharply before solving its source image. The possible potential packets are $n\wedge C_{16}^{\prime}$, $T_{15}$, $p\wedge n\wedge b_{15}$ and $p\wedge C_{14}$. Closure eliminates $C^{\prime}_{16}$ and $T_{15}$; the pure Rarita condition then requires $b_{15}=0$, since the null axis parameter must be in the radical socle. The remaining condition is $\delta_{14}C_{14}=0$, whose exact target rank is 2,175 from the previous null matter calculation. Thus the strict matter **target** rank ceiling is $(36+84\cdot16+9\cdot16+2175)\cdot256=946{,}944$. Whether the frozen source reaches it in the metric-zero space is not asserted here.

## Literal potential continuation

The [literal grade-29 replay](physical-fk-frozen-grade29-literal-normal-tiles-20261119.md) supplies the finer rank left open above. Its 34 GPU blocks at each of two primes exhaust all 171,264 raw matter rows on a minimal active column. This is before quotienting flat matter and at fixed metric. It closes the actual grade-29 first-normal connecting tile into grade 25.
