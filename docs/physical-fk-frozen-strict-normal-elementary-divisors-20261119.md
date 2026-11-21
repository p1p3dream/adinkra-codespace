# The strict matter map has only simple normal elementary divisors

19 November 2026. The first-normal obstruction now covers **every** nonzero strict null-flat matter potential, not just the top transverse sector or the gauge image used for the equivariant split. No such potential has a flat lift modulo \((p^2)^2\) with nonzero reduced value. This gives the exact normal elementary-divisor counts for the strict matter map.

## The radical forces a test on the top exterior degree

Let \(q=p^2\) and let \(L\) send an ordinary three-form potential \(A_3\) to the two curls \((p\wedge A_3,p\wedge\psi(A_3))\), with the frozen strict order-one gravitino projection. At fixed \(p_*\ne0\) on the null cone, use the same normal family as in the [literal first-normal test](physical-fk-frozen-strict-first-normal-obstruction-20261119.md). Write \(\mathcal A_2\) for its regular PBW algebra over \(k[q]/(q^2)\) and \(\mathcal A_0=\mathcal A_2/(q)\). The reduction
\[
J_2=\operatorname{im}\bigl(\ker L_{\mathcal A_2}\longrightarrow\ker L_{\mathcal A_0}\bigr)
\]
is a **right submodule** over \(\mathcal A_0\). To see this, lift an arbitrary right multiplier to \(\mathcal A_2\); the curvature operators are on the left, so right-multiplying an actual flat lift gives another one. In particular, this works for any of the 16 generators of the exterior radical on the reduced shell. Their squares need not vanish on the thickening.

If \(J_2\) contains a nonzero column, choose a nonzero radical mask of minimal degree in that column, then multiply on the right by its exterior complement. This isolates a nonzero coefficient in top degree. Every higher-degree mask must meet the chosen complement, and any same-degree survivor must be the chosen mask itself. Commuting the right exterior product past the active Clifford coefficients only introduces their invertible parity sign. This produces a nonzero top-degree element **still in \(J_2\)**.

The [exact strict null kernel](physical-fk-frozen-null-flat-matter-kernel-20261119.md#exact-ranks-at-all-exterior-degrees) says that a top-degree flat potential is precisely \(p_*\wedge C_{\rm top}\) with \(C_{\rm top}\) transverse. A longitudinal \(b_{16}\) has no compensating degree-15 tail in that socle. But the [complete first-normal rank certificate](physical-fk-frozen-strict-first-normal-active-rank-20261119.md) excludes every nonzero such \(C_{\rm top}\), over the entire active regular algebra. Thus \(J_2=0\). This step is why no separate lower-radical elimination is needed for the first-normal question.

## Exact Smith counts and all normal thickenings

The strict map is injective over the nonnull fraction field. At a smooth null point, a Smith diagonal factor \(q^e\) with \(e\ge2\) would give a nonzero null kernel class that lifts modulo \(q^2\). None do. Every positive elementary divisor is therefore exactly \(q\) up to a unit.

On the full regular PBW carrier the number of domain coordinates is \(165\cdot 2^{32}\). The already verified null kernel gives the count of positive elementary divisors. The [combined receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-strict-normal-elementary-divisors.json) records:

| Normal exponent | Exact multiplicity |
|---|---:|
| 0 | 707,912,400,896 |
| 1 | 757,202,944 |
| 2 or higher | 0 |

The corresponding assertion is global for polynomial columns on every exact normal thickening. Let \(S=k[p_0,\ldots,p_{10}]\), and write \(L_{q^n}\) for the operator modulo \(q^n\). Any element of \(\ker L_{q^2}\) reduces to zero at every nonzero null momentum by restricting to its normal family and applying the argument above. Its reduction is therefore zero coefficientwise in the irreducible reduced ring \(S/(q)\), including as a polynomial at the vertex. For \(n>2\), factor off \(q\) and repeat, using freeness of the PBW modules over the central ring. This gives the exact formula
\[
\ker L_{q^n}
   = q^{n-1}\ker L_q\qquad(n\ge1),
\]
where a reduced kernel column is mapped to \(q^{n-1}\) times any lift; the choice of lift is irrelevant modulo \(q^n\). The reverse inclusion is immediate. This concerns powers of the mass-shell equation, not a quotient by a power of the full origin ideal.

## What this isolates in the frozen source problem

All central torsion in the polynomial cokernel of \(L\) is killed by \(q\). Away from \(q=0\) the matrix is everywhere injective with locally free cokernel, so central torsion is \(q\)-primary. If \(Lx=q^n y\), the thickening result factors \(x=q^{n-1}z\), hence \(Lz=qy\). The connecting map in the reduction by \(q\) identifies that torsion exactly with \(\ker L_q\), viewed as a module over \(S/(q)\). In particular there is no extra origin-supported submodule inside this \(q\)-torsion: the latter is isomorphic to a submodule of the free reduced PBW domain.

For the complete frozen **source** map, a shift preserving ordinary curvatures modulo \(q^n\) has its literal matter potentials only in the last normal layer. The nonzero null matter gauge image cannot be the reduction of such a shift at any \(n\ge2\). This does not give the Smith list of the full old-source extraction, whose map into the potentials can have its own rank and lifting defects. It does not undo the exact-shell physical split or construct the missing off-shell \(F,K\).

The [full source factorization](physical-fk-frozen-full-source-normal-factorization-20261119.md) identifies how the two Smith calculations fit: the strict target projection changes a precursor exponent by at most one. It places a finite bound on the remaining old-source filtration without assuming its ranks equal the strict target ranks.
