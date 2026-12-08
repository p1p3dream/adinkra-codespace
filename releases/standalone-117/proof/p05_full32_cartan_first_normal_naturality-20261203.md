# Pinned pullback first normal and the non-null Cartan ghost-two check

**Result.** The pinned pullback first-normal map is injective on all 256 null solution states. The degree-four torsion over the unramified trait is exactly 256 simple normal factors, with no thicker factor. Independently, Cartan ghost-two cohomology vanishes at every geometric non-null momentum. Neither conclusion requires a new matrix rank run.

## Non-null \(H^2(B)\)

The whole Cartan exhaustion (upstream archive: `p05_full32_cartan_artinian_null_exhaustion-20261203.md`) gives
\[
 \dim H^2(B_k)=78\cdot256=19968 .
\]
At each ghost degree the coefficient space at fixed momentum is finite-dimensional, and the differential is polynomial in momentum. Thus \(\dim H^2(B_p)\), the middle dimension minus the two neighboring ranks, is upper semicontinuous. In a nonempty open neighborhood of \(k\) it is at most \(19968\); this open meets the non-null locus in a dense open.

On the Cartan polynomial complex the physical left charges anticommute with the differential, preserve ghost degree, and satisfy the exact Clifford relations for the momentum bilinear. At \(p^2\ne0\), this bilinear has rank 32 by the Clifford slash identity. Over an algebraic closure its Clifford algebra is a full matrix algebra with simple dimension \(2^{16}=65536\). Thus any nonzero \(H^2(B_p)\) on that locus would have at least \(65536\) states. This gives vanishing on the open just found.

The vector and bivector Cartan ideals and the differential are Spin-covariant. Simultaneous dilation of \(\lambda,\theta\) by \(s\ne0\) conjugates \(d_p\) to \(d_{s^2p}\), since \(\lambda\partial_\theta\) stays fixed and the momentum wedge is multiplied by \(s^2\). Over an algebraic closure any two non-null vectors are related by these scalings and an isometry of determinant one, lifted to Spin. Hence the vanishing holds at every geometric non-null point and descends by field extension. This argument is only about \(H^2(B)\), not the whole non-null cohomology of \(B\).

## First-normal naturality for the actual pullback

Work over \(R=\mathbb Q[[\delta]]\) with the pinned normal \(p=k-2\delta\ell\). Write
\[
 J_R^g=\{(x,l):\pi x=f_\delta(l)\},\qquad d_J(x,l)=(d_Ax,d_Ll).
\]
A fixed linear coefficient section of \(\pi\) splits the defining sequence degreewise, not as complexes. In particular \(J_R^g\) is finite free and its reductions modulo \(\delta,\delta^2\) are the actual pullbacks over those rings. The projection \(p_A(x,l)=x\) is a regular **chain map**, although \(\delta\)-dependent sections of the pullback need not be chain maps.

For a cycle \(j_0\in J_k^3\), choose a lift \(j\in J_R^3\) satisfying the full pullback condition. Then the first normal is
\[
 \beta_J[j_0]=[(d_Jj/\delta)\bmod\delta],\qquad
 (p_A)_*\beta_J[j_0]=\beta_A[(p_A j)\bmod\delta] .
\]
Projection commutes with the differential and with division on divisible pairs. This is naturality of the connecting map for the actual mod-\(\delta^2\) complexes. It does not identify an arbitrary ambient lift with a pullback lift. In this case all closed fields have relative component zero at \(k\), by injectivity of the five relative field images and vanishing of the old Cartan image. One can therefore also use a constant coefficient ideal representative \(j=(x_0,0)\) for each solution and evaluate \((D_Ax_0,0)\) directly.

By the specialized exact sequence and \(H^2(B_k)/P=0\), the map \((p_A)_*:H^3(J_k)\to H^3(A_k)\) is the 256-dimensional isomorphism onto the ordinary wave. The archived ordinary first-normal transport (upstream archive: `p05_full32_pure_spinor_full_first_normal_transport-20261203.md`) makes \(\beta_A:H^3(A_k)\to H^4(A_k)\) an isomorphism, under the archived polynomial-resolution premise. Constant Spin frame transport and a unit rescaling of the transverse normal preserve this. In normalized Witt coordinates \(p^2=2t=-4\delta\), so the normal remains unramified and differs from the archived scalar normal only by a unit. The composite \((p_A)_*\beta_J\) is therefore an isomorphism. Hence \(\beta_J\) has rank \(256\) and is injective, and \((p_A)_*:H^4(J_k)\to H^4(A_k)\) is surjective. This does not assert that the latter has zero kernel.

## Simple elementary factors

Since the trait complex is degreewise free, the coefficient exact sequence gives
\[
 0\longrightarrow H^3(J_R)/\delta H^3(J_R)
 \longrightarrow H^3(J_k)
 \xrightarrow{\partial} H^4(J_R)[\delta]\longrightarrow0 .
\]
The first normal is reduction to \(H^4(J_k)\) after \(\partial\). Its injectivity forces \(H^3(J_R)/\delta=0\), hence \(H^3(J_R)=0\) by Nakayama. It also forces reduction to be injective on \(H^4(J_R)[\delta]\), which now has dimension \(256\). A cyclic summand of length \(m\ge2\) would supply a nonzero element killed by \(\delta\) lying in \(\delta H^4(J_R)\), and thus reducing to zero. Therefore the \(\delta\)-primary torsion of \(H^4(J_R)\) is exactly \((R/\delta)^{256}\). Equivalently there are 256 positive elementary orders, all one, in the degree-three differential after unit cancellation. The free equation part and the full null \(H^4(J_k)\) are not determined here.

These are statements about the minimal polynomial complexes under the archived ordinary comparison, not an identification of a kinetic, a regulated pairing, or a completed-domain result.

[Exact bindings](../evidence/p05_full32_cartan_first_normal_naturality-20261203.json) |
Binding checker (upstream archive: `p05_full32_cartan_first_normal_naturality.py`).
