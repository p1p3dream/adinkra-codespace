# Exact normal resolution ranks for the 11D physical shell module

20 November 2026. The earlier [exterior restriction](physical-fk-frozen-physical-cokernel-total-torsion-20261120.md#the-resolution-cannot-even-have-bounded-ranks) gave a degree-seven lower bound for rank growth. Over the normalized smooth normal ring, the selected physical module now has an exact minimal right-PBW resolution after passing to one active matrix corner. Its Poincaré series is
\[
\sum_{n\ge0}\beta_n z^n=\frac{1+z}{(1-z)^{15}}.
\]
Thus the actual normal growth has degree **14**, not merely seven. This concerns the already verified selected massless curvature module, not a new regular source \(K\).

## The normalized algebra and the simple module

Localize the full momentum ring at the generic prime \((q)\), \(q=p^2\), and use the same unramified normal transport as for the literal physical equation cokernel. Over the resulting discrete valuation ring \(O\), with uniformizer \(\pi\) a unit times \(q\) and residue field \(k\), there are 16 active charge generators with constant nondegenerate form and 16 other generators with common square \(\pi\). Distinct generators anticommute in the normalized basis. The active Clifford algebra splits over \(O\): pair its constant generators into hyperbolic pairs over \(\mathbf Q(i)\) and use exterior multiplication and contraction. Its matrix size is 256. The normalized active parity element can be taken with square one; multiplying each normal generator by it makes the normal generators commute with the active matrix algebra and leaves their squares unchanged. PBW dimensions then identify the full algebra as \(\operatorname{Mat}_{256}(A)\), where
\[
A=O\langle x_1,\ldots,x_{16}\rangle/
(x_ix_j+x_jx_i \ (i\ne j),\ x_i^2-\pi \ (1\le i\le16)).
\]
The normalized selected shell module is killed by \(\pi\) and every normal generator, and it has rank 256 over the residue field by the actual physical curvature calculation. Under the active matrix-corner equivalence it is therefore \(k\), with all \(x_i\) zero.

## A free harmonic resolution

Put \(S_n=O[y_1,\ldots,y_{16}]_n\), \(S_n=0\) for \(n<0\), and set \(H_n=\ker(\Delta:S_n\to S_{n-2})\), \(\Delta=\sum_i\partial_i^2\). The characteristic-zero Laplacian is onto for \(n\ge2\). One triangular inverse uses \(\Delta(r^2 f)=2(16+2\deg f)f+r^2\Delta f\), with \(r^2=\sum y_i^2\), and then corrects by higher powers of \(r^2\); the coefficients divided by in this recursion are nonzero integers and hence units in \(O\). In particular \(H_n\) is free and commutes with reduction modulo \(\pi\).

Use left free terms \(K_n=A\otimes_O H_n\) with
\[
d(a\otimes f)=\sum_i a x_i\otimes\partial_i f.
\]
The partials preserve harmonicity and \(d^2=\pi\Delta\), so this is a chain complex. To prove exactness, first reduce modulo \(\pi\). The algebra becomes the 16-generator exterior algebra, in which the full complex \(P_n=\Lambda(k^{16})\otimes_k k[y]_n\) resolves \(k\). This can be checked by dividing monomials by the products of their factorials and splitting the complex by multidegree: every nonzero multidegree contracts against the sum of its active exterior variables. The map \(\Delta:P_n\to P_{n-2}\) is onto and commutes with the differential. Therefore the harmonic kernel complex \(\overline K\) has homology \(k\) in degrees 0 and 1 and zero in higher degrees, by the long exact sequence for \(0\to\overline K\to P_n\xrightarrow{\Delta}P_{n-2}\to0\).

Over \(O\), \(H_0(K)=A/\sum_i Ax_i=k\), since \(x_i^2=\pi\). For the exact coefficient sequence \(0\to K\xrightarrow{\pi}K\to\overline K\to0\), the connecting map \(H_1(\overline K)\to H_0(K)\) is nonzero: the reduced cycle \(x_1\otimes y_1\) lifts to an element with boundary \(x_1^2=\pi\), so its divided boundary is the class of 1. It is an isomorphism between one-dimensional residue spaces. The remaining long exact sequence says multiplication by \(\pi\) is surjective on every \(H_n(K)\) for \(n\ge1\). These homology modules are finite over the central local ring, so Nakayama's lemma makes them zero. This establishes exactness in every degree, not just the degrees checked numerically.

The same proof applies to right free terms by reversing the multiplication, or by the generator-fixing anti-involution of \(A\). All differential entries lie in the augmentation ideal \((x_i)\), the unique maximal ideal: it contains \(\pi\), and modulo \(\pi\) the augmentation ideal of the exterior algebra is nilpotent. Thus the resolution is minimal, and
\[
\beta_n=\operatorname{rank}_O H_n
=\binom{n+15}{15}-\binom{n+13}{15}
\]
with the second term zero for \(n<2\). The first terms are \(1,16,135,800,3740\), followed by degree-fourteen growth. These are exact active-corner projective multiplicities, not counts of full \(2^{32}\)-dimensional free PBW modules. A full free right-PBW term in degree \(n\) must have at least \(\lceil\beta_n/256\rceil\) free generators after normal extension.

For the torsion-free quotient of the literal equation cokernel, the same exact Tor dimensions reappear shifted by one for degrees at least three. The full ambient cokernel has a length-one free presentation, so the connecting map gives \(\operatorname{Tor}_{n+1}(C_E/\mathcal T,k)\simeq \operatorname{Tor}_n(\mathcal T,k)\) in the active corner for \(n\ge2\). Neither the massless torsion nor its removal leaves a bounded or periodic regular right-PBW resolution.

## The same exact ranks on every nonzero null chart

The argument uses a discrete valuation ring only to state the generic computation, not for exactness. At a nonvertex mass-shell prime, choose a null chart with unit \(a\), make the same étale extension \(\tau^2=a\), and localize over the given prime. The exact charge transport separates the constant active matrix algebra and the orthogonal normal charges with square \(\pi\), where \(\pi\) is a nonzerodivisor in the central local ring \(O\). The selected physical module is locally free of rank 256 over \(O/(\pi)\), by transport of its 256-dimensional fixed null solution. The normal charges act as zero there. Its matrix-corner module is a projective rank-one \(O/(\pi)\)-module and hence free of rank one locally. Thus it is the augmentation module \(O/(\pi)\), not the transverse residue field unless the central prime is generic.

In the harmonic proof replace \(k\) in the reduced exterior complex by \(O/(\pi)\). Multidegree contraction is over this ring itself, so the reduced harmonic homology is \(O/(\pi)\) in degrees zero and one. The divided boundary of \(x_1\otimes y_1\) is still 1. The connecting map is an isomorphism, and Nakayama applies because \(\pi\) lies in the central maximal ideal. The resulting harmonic resolution of \(O/(\pi)\) is minimal over the local Clifford corner: its entries \(x_i\) vanish in the simple residue module. Consequently the same Betti numbers, and the same shifted Tor ranks for the torsion-free quotient, hold on the entire punctured quadric in these normalized local charts. This assertion does not require a free transverse resolution for \(O/(\pi)\) as a residue field.

The [literal normal and harmonic arithmetic replay](../results/fk_eq40_20261031/physical-fk-selected-normal-exact-Betti-20261120/exact.json) checks the 16 square coefficients, the 256-dimensional simple fibre and the explicit Laplacian right inverse in the first 153 target monomials. The exactness and the all-degree Betti formula follow from the proof above. No vertex Betti table, off-shell gauge lift, or completed 77-column physical verdict is claimed here.

The [separate vertex theorem](physical-fk-selected-vertex-torsion-Betti-20261120.md) computes the first two Betti numbers of the torsion-free equation quotient at the vertex. It uses the actual normal inclusion and its vanishing first Tor map, not a specialization of these harmonic ranks.
