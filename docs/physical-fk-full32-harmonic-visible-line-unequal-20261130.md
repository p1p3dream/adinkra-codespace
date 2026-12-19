# A paired line forces one exceptional first syzygy even with unequal harmonic lists

30 November 2026.

The finite character identity for twisted harmonic syzygies does produce the required virtual compact defect. The [previous directional test](physical-fk-full32-harmonic-twist-quadric-pairing-20261129.md) rules out one active simple when the two signs have equal total harmonic multiplicity. The stronger necessary condition below allows **different** lists at the two signs. One sign must have one extra first syzygy with a trivial compact twist, the physical line must have nonzero component in its weighted constant, and all remaining directional degrees must pair by the opposite Ward dual. A line supported only in higher syzygies or their duals cannot hide the mismatch. No twist or copy-count census is used.

## Which socle components are directional

Work after active matrix extraction. Let \(Q\subset\mathbb P(N)\) be the smooth directional quadric, of dimension 14, and \(\mathcal H\) the cohomology sheaf of the directional complex at cochain index zero. The actual harmonic syzygies \(\bar Z_r\) have
\[
 \mathcal H(\bar Z_r)=\mathcal O_Q(1-r),\qquad
 \mathcal H(\bar Z_r^{\mathrm{Ward}\,\vee})=\mathcal O_Q(r).
\]
A trivial radical line maps to this sheaf by its constant socle vector. A compact twist \(T\) simply tensors each sheaf with \(T\).

- A regular free exterior summand is invisible, since its directional complex is exact. A direct syzygy \(\bar Z_r\) for \(r\ge2\) is also invisible to a constant socle vector, since \(\mathcal O_Q(1-r)\) has no sections.
- In \(\bar Z_1\), the weighted constant maps to the nonzero constant section from the normal Clifford-square boundary calculation. The other socle vector, the ordinary PBW top, is a directional boundary wherever \(y\ne0\): it is wedge by \(y\) of a complementary degree-15 exterior vector. Thus only the weighted constant in a first syzygy contributes in degree zero.
- In a Ward-dual syzygy the whole compact socle \((H_r)^\vee\) maps injectively to the sections of \(\mathcal O_Q(r)\), in fact isomorphically. This applies also after tensoring with \(T\).

For the last assertion, fix an isotropic \(y\) and put \(h_y(z)=b(y,z)\). The harmonic polynomial \(h_y^r\) lifts to the degree-one directional cycle
\[
 z_r(y)=d_r(1\otimes h_y^r)=r x_y\otimes h_y^{r-1}.
\]
Its top class is \(h_y^r\). It is a cycle because \(x_y^2=q b(y,y)\), and is not a boundary because any directional image has zero module-top class. The other pointwise homology line has zero top projection. For \(r=1\) it is the weighted constant, which belongs to the radical image because an orthonormal generator squared gives the weighted \(q\) slot before specialization. For \(r\ge2\) propagate the statement in the free ambient exact sequence: lift that other line inside the radical of the free cover, then apply \(x_y\). The resulting class has exterior degree at least two in the actual homogeneous image, so has zero top. The first line propagates by lifting \(1\otimes h_y^{r-1}\), giving the displayed direction. This uses the actual centrally split harmonic sequences, not the smaller pointwise image of a normal readout.

A dual socle functional consequently evaluates on the surviving top cycle as \(\lambda(h_y^r)\), up to normalization. These powers span the harmonic top: by the harmonic symmetric pairing, annihilating all isotropic powers would mean a homogeneous harmonic polynomial vanishes on \(Q\), hence is divisible by the quadratic defining \(Q\). The harmonic summand is complementary to that quadratic multiple. Thus the dual map is injective, and both sides have the same dimension by the degree-\(r\) homogeneous coordinate ring of \(Q\). In particular a nonzero compact-invariant component in a dual summand is visible; it can occur only if its twist pairs with the relevant \(H_r\) in the required parity. In a direct sum there is no cancellation between distinct summands.

## Full-quadric pairing forces a degree-zero component

Let \(M_v\) and \(M_i\) denote the visible and invisible sides of a candidate pair, respectively. There must be exactly one of each. Indeed, on a generic projective line transverse to \(Q\), the two full cohomology sheaves before removing the candidate lines have torsion lengths \(2m_\pm\). Removing a visible line subtracts 2 from the torsion length and produces a free quotient of degree \(-1\); removing an invisible line subtracts 0 and produces a free quotient of degree \(+1\). The line degrees must reverse under Ward duality, and the torsion lengths must agree. Therefore \(m_v=m_i+1\). This step does not require equal distribution or even equal totals of harmonic summands.

Keep the full directional quadric rather than just the line. On the invisible side the line quotient has cohomology with torsion \(\mathcal H(M_i)=\bigoplus_k\mathcal O_Q(d_{i,k})\otimes T_{i,k}\) and free quotient \(\mathcal O(1)\). The standard opposite dual-complex calculation gives torsion of its Ward dual
\[
 \bigoplus_k\mathcal O_Q(1-d_{i,k})\otimes T_{i,k}^{\vee}.
\]
Explicitly the dual contribution is \(\mathcal Ext^1(\mathcal H(M_i)(1),\mathcal O)\), which shifts a quadric twist \(d\) to \(1-d\). The cohomology before dualizing has projective dimension at most one at each ambient stalk: the torsion is locally free on a smooth divisor and the other quotient is free. Thus the dual-complex argument applies with no additional higher-Ext term.

If the two actual line quotients were Ward dual, the torsion on the visible side would be this list of line bundles. Consequently its section \(\phi\) must fit in the exact sequence on \(Q\)
\[
 0\longrightarrow\mathcal O_Q
 \xrightarrow{\ \phi\ }
 \bigoplus_j\mathcal O_Q(d_{v,j})\otimes T_{v,j}
 \longrightarrow
 \bigoplus_k\mathcal O_Q(1-d_{i,k})\otimes T_{i,k}^{\vee}
 \longrightarrow0 .
\]
In particular the section cannot have a zero locus that produces additional torsion on \(Q\). This exact sequence splits as a sequence of bundles, because \(H^1(Q,\mathcal O_Q(t))=0\) for every \(t\). That vanishing follows from the hypersurface restriction sequence in \(\mathbb P^{15}\), whose line bundles have no intermediate \(H^1\) or \(H^2\). If compact equivariance is required, average a splitting over the compact group.

A retraction to \(\mathcal O_Q\) is zero on every positive-degree summand. The section into a negative-degree summand is itself zero. Hence the identity \(r\phi=1\) must come from the degree-zero summands. The only such harmonic sheaf is \(\bar Z_1\). Thus a visible physical invariant line must have a nonzero weighted-constant component in a first syzygy with an invariant twist vector of the required parity. A visible line in duals alone can pass the generic nonzero-section test but **cannot** pass this actual paired test.

The ordered splitting degrees of the middle term now agree with one trivial \(\mathcal O_Q\) plus the \(1-d\) transforms of the opposite degrees. Since maps from a degree to any strictly lower degree vanish, an equivariant isomorphism also identifies the compact twist representation at each degree; parity conditions may give further restrictions. Thus, at the directional multiplicity level, the visible side is the Ward-dual harmonic list of the invisible side with just one exceptional first syzygy. Equality of total field dimensions would then require the visible side to have one fewer free exterior copy, counting dimensions of free twists. None of these necessary equalities alone establishes the original module isomorphism.

The [one-sided wave control with regular old readout](physical-fk-full32-old-readout-wave-chart-20261130.md) is the basic sharp comparison: a first top-weighted lattice versus a regular exterior copy. It has the one exceptional harmonic rank and the actual local physical pairing, but the two signs are not related by Lorentz transport. A genuinely Lorentz-transported list cannot have the required unequal harmonics. This leaves nonsplit different gauges or different action hypotheses outside the direct-sum obstruction, not a reason to scan twists.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-harmonic-visible-line-unequal-exact.json) and [checker](../scripts/fk/seal_component_full32_harmonic_visible_line.py) verify the unequal-rank possibilities and test the isotropic top-line argument in actual four-generator harmonic degrees 2 and 3. The full result is the exact quadric bundle sequence and splitting argument above.
