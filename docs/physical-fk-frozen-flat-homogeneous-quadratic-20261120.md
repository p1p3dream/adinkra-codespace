# Complete homogeneous quadratic strict-flat three-form image

The [complete momentum-cutoff-two theorem](physical-fk-frozen-flat-complete-momentum-cutoff-two-20261120.md) supersedes the remaining-window statements in this note. All solutions through that cutoff are homogeneous quadratic.

20 November 2026. On the reduced polynomial null shell, the strict-flat three-form target has dimensions **0, 0, and 345,488** at homogeneous momentum degrees zero, one, and two, respectively. Arbitrary mixtures of exterior PBW grades are allowed within each fixed momentum degree. The unchanged frozen source reaches the entire quadratic target with zero ordinary quotient metric. This is a statement about the three-form projection of the strict-flat kernel. It is not a characterization of its source preimages or a regular off-shell gauge arrow.

## Why mixed exterior grades cannot add a target

Use the [literal null reduction](physical-fk-frozen-null-flat-matter-kernel-20261119.md#exact-reduction-at-every-radical-degree). At nonzero null \(p\), write the closed three-form as
\[
A(p)=p\wedge(C(p)+n\wedge b(p)),\qquad p\cdot n=1,
\]
where both \(C\) and \(b\) are transverse. The remaining flatness conditions are
\[
X_R=0,\qquad P\,T_9(\nabla C)+(1-W_9T_9)X_A=0,\qquad X=\nabla b,\ P=\Gamma(p).
\]
The subscripts project the derivative spinor label to the radical and active components. The radical derivative is exterior multiplication, and the active derivative is a sum of exterior multiplication and contraction with the Clifford bracket. In the transverse trace \(P\,T_9(\nabla C)\), the active derivative is killed since its spinor label lies in \(\ker P\), preserved by transverse gamma multiplication.

Suppose \(A\) is homogeneous of momentum degree \(d\), with no PBW purity assumption. Along \(p_z=zp\), choose \(n_z=n/z\). The transverse plane and the two spinor projectors are unchanged. The unique decomposition gives
\[
C(p_z)=z^{d-1}C(p),\qquad b(p_z)=z^d b(p).
\]
The radical wedge, the active wedge, and \(1-W_9T_9\) carry no factor of \(z\). The active contraction carries one factor of \(z\) from the Clifford bracket. Consequently, the second literal equation has just two powers: \(z^d\) times the transverse radical-wedge and active-wedge terms, and \(z^{d+1}\) times \((1-W_9T_9)X_A^{\mathrm{contr}}\). The equation holds for all \(z\ne0\), so the latter coefficient vanishes separately.

On transverse vector-spinors \(1-W_9T_9\) is invertible, and the active bracket is nondegenerate. Every active interior contraction of \(b\) therefore vanishes. The other literal equation, \(X_R=0\), makes every radical wedge annihilate \(b\). Together they force \(b\) into the top radical exterior line, of PBW degree 16, even for mixed-PBW input. The remaining flatness equations contain only exterior multiplication on PBW factors. They raise each PBW degree by one and do not couple them. This splitting holds at every fixed homogeneous momentum degree.

For \(d\leq6\), \(\iota_p A=-p\wedge b\) is a degree-\(d+1\) polynomial taking values in the radical determinant line tensored with the constant \(\Lambda^2 V\). The [determinant-line calculation](physical-fk-frozen-flat27-quadratic-target-20261120.md#the-exceptional-longitudinal-degree-16) gives degree \(-8\) on every projective null line in the smooth quadric. Since \(d+1-8<0\), the section vanishes on each such line and hence on the full reduced cone. Thus \(b=0\) through momentum degree six. This does not rule out longitudinal terms in a sum of different momentum degrees: the two powers of \(z\) can then receive contributions from different summands.

As a convention check, the literal null identities and active projector were replayed over the rationals at scales \(1,2,-3\), on all 1,440 independent two-form/spinor coordinates per scale. The proof uses the whole ray, not inference from those three scale samples.

## Target and actual frozen image

With \(b=0\), both exterior multiplication and interior contraction by \(p\) kill \(A\). The polynomial Koszul identity gives \(A=p\wedge\iota_p B\): the target is zero below momentum degree two; at degree two \(B\) is constant. By the homogeneous argument the pure PBW sectors form a direct sum. The characteristic-zero target and image are:

| Exterior PBW degree | Quadratic dimension | Exact frozen lift |
|---:|---:|---|
| 0 through 27 | 0 | Not needed |
| 28 | 182,182 | [Degree-four source](physical-fk-frozen-flat28-quadratic-exact-20261120.md) |
| 29 | 128,128 | [Degree-three source](physical-fk-frozen-flat29-quadratic-exact-20261120.md) |
| 30 | 31,461 | [Three exact irreducible lifts](physical-fk-frozen-flat30-quadratic-complete-exact-20261120.md) |
| 31 | 3,552 | [Two exact irreducible lifts](physical-fk-frozen-flat31-quadratic-target-20261119.md) |
| 32 | 165 | [Top-volume lift](physical-fk-frozen-flat-top-volume-gauge-20261119.md) |
| **Total** | **345,488** | **Every quadratic target** |

The lift statements use the full literal output and zero quotient metric, not only the highest PBW output coefficient. Their polynomial covariant extensions cover the entire corresponding irreducible target. Adding them realizes any sum across the five PBW grades. The lift uses source terms of differing momentum degrees; the homogeneous condition here is on the output three-form, not the source.

[Exact joint receipt and literal ray controls](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat-homogeneous-quadratic-20261120/). The [normal obstruction](physical-fk-frozen-strict-normal-elementary-divisors-20261119.md#exact-smith-counts-and-all-normal-thickenings) still excludes prolonging nonzero reduced matter as a curvature-flat value to \(q^2=0\). No physical off-shell \(K\) or irreducibility theorem follows from this calculation.
