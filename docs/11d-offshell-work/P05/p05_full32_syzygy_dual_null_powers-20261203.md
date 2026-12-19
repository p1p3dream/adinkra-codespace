# A single split family of charge pairs detects the entire dual syzygy head

**Decision.** In the harmonic syzygy construction with the specified PBW/Fischer norms and componentwise charges, no dual tail component can belong both to the common radical kernel and to all the necessary pair-image closures. This holds even with arbitrary spectator Hilbert multiplicities and only one compact involution with eight fixed and eight reversed labels. Together with the [primal almost-every-pair estimate](p05_full32_harmonic_cycle_charts_top_preimages-20261203.md), it excludes a matched single simple crossing on the full primal plus opposite-dual assembly for a **real analytic link**. One cannot use the real-pair averaging estimate unchanged for a link assumed covariant only under the one involution.

## 1. Test the actual head generators

Write Z_k for the integral cycles in C tensor H_k, k>=1, in the [harmonic resolution](p05_full32_syzygy_word_norm_singlet-20261203.md). After reducing at delta=0 they embed in the regular exterior module tensor H_k. Their head, the quotient by all radical-generator images, is H_(k+1): D(1 tensor P)=grad P represents its generator P. Minimality of the presentation proves this statement even at the low trace exception. The opposite order has the same central exterior action, up to the fixed chart identification. A common-null vector in the continuous opposite dual annihilates the radical images, so is exactly a functional on this head (with the induced spectator covector). Parity twists of the charges preserve their images.

For a real orthonormal v,w let W=q_v q_w and z=v+i w. The polynomial P_z(X)=(z dot X)^(k+1) is harmonic since z dot z=0. Its integral gradient reduces to a one-form proportional to z (z dot X)^k. W wedges it with v and w, giving **zero on the nose**. Consequently the true opposite-dual word, a nonzero scalar times the continuous transpose, has closed-image containment
[
  \overline{\operatorname{im}W_{\rm dual}}
      \subseteq \operatorname{Ann}(\ker W_{\rm opposite}).
]
In particular any candidate functional on the dual head must kill P_z for this pair. This step asks only for membership in the closure; no lower singular-value estimate or inverse is used. Direct-sum projections preserve the requirement, independently of any mixing by the kinetic.

## 2. The split pairs span, not merely a few directions

Split the real 16 labels into positive and negative 8-planes for the involution. Take v and w on the respective unit spheres. Every such pair is exchanged with the sign required by the word-index test. For a real link all these pairs are available even without the involution. The polynomials P_z for these choices span the complex harmonic space of their degree.

Here is an elementary density check. A functional on homogeneous harmonics is represented via the nondegenerate bilinear Fischer pairing by a harmonic polynomial F of that same degree. Its evaluation on P_z is a nonzero factorial times F(z). By homogeneity, vanishing on the tested z implies F(x,i y)=0 for real x,y with |x|=|y|. Divide the polynomial F(x,i y), in the last coordinate of y, by the split quadratic |y|²-|x|², leaving a linear remainder A(x,y') y_last+B(x,y'). On the nonempty real open set |x|²>|y'|², evaluating at the two opposite real roots forces A=B=0. Both polynomial coefficients thus vanish identically. Undoing the change of variables, F is divisible by the ordinary complex squared radius. A harmonic homogeneous polynomial divisible by that radius vanishes: multiplication by the radius squared is Fischer-adjoint to the Laplacian under the positive Hermitian Fischer norm, so its image is orthogonal to all harmonics. This proves the spanning assertion for every degree, without choosing a different involution for different coefficients.

Test on arbitrary spectator vectors as well: P_z tensored with any spectator is killed by the corresponding primal word, and their linear span is dense in the head tensor spectator. Continuity forces the dual functional to vanish. This argument applies componentwise, including to genuinely mixed candidates; there is no cancellation between the two charge summands in a word-image closure.

## 3. What this settles, and what it does not

For an actual real link, the [primal bound](p05_full32_harmonic_cycle_charts_top_preimages-20261203.md) puts any square-summable remaining primal-top profile in the actual word image for almost every real pair. The necessary condition for a single crossing is nonmembership for **every** such pair. The finite exceptional early site types, if included with their stated uniform norms and spectator identities, cannot change the contradiction: their word images are closed, so any admissible early component also has an actual preimage for the chosen pair. This rules out the matched crossing, not the existence of the analytic charge charts.

For the single compact involution alone this proof still eliminates the dual tail and the earlier pairwise estimate still excludes the canonical identity amplification. A general compact-only primal profile requires its own estimate on the available pairs. The proof does not cover changes of Hilbert norm unboundedly inequivalent to these chart norms, charges mixing the sites, or a change of the physical gauge or source contract.
