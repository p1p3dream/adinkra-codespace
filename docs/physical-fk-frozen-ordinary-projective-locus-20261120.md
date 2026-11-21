# No finite free gauge resolution on the frozen null quadric

20 November 2026. The literal frozen \(H_{320}\oplus\Psi\) ordinary extraction splits as a right-PBW map exactly away from the mass shell. On the mass shell its actual kernel and image have infinite right-PBW projective dimension at every central prime. Thus the [saturated constrained arrow](physical-fk-frozen-ordinary-saturated-kernel-20261120.md) cannot be replaced by a finite-length exact tower of free regular right-PBW parameter modules resolving the same kernel. This does not exclude finite free generators with an infinite tower of relations, or a different source and extraction.

## The four modules

Let \(R=\mathbf Q(i)[p_0,\ldots,p_{10}]\), \(q=p^2\), \(\mathcal D\) the finite momentum-PBW algebra over \(R\), and \(L=\mathcal D^{321}\) the frozen free source. Use the literal potential extraction \(A=(h,A_3)\), retaining the unquotiented metric, and the literal ordinary curvature map \(F_{\rm ord}\). Set \(M=\ker A\) and \(K_{\rm ord}=\ker F_{\rm ord}\). The [ordinary kernel theorem](physical-fk-frozen-ordinary-kernel-factorization-20261119.md) identifies \(K_{\rm ord}=\operatorname{im}K_{\rm vec}\oplus M\). The exact timelike ranks, transported on the nonnull orbit, give:

| Right-PBW module | Rank on one nonnull minimal Clifford module | Generic rank over \(R\) | First rank mod 256 |
|---|---:|---:|---:|
| \(M\) | 6,213,601 | 407,214,555,136 | 225 |
| \(K_{\rm ord}\) | 6,934,497 | 454,459,195,392 | 225 |
| \(\operatorname{im}A\) | 14,823,455 | 971,469,946,880 | 31 |
| \(\operatorname{im}F_{\rm ord}\) | 14,102,559 | 924,225,306,624 | 31 |

The middle column is multiplied by \(2^{16}\) to recover central rank. The vector image itself is \(\mathcal D^{11}\); its inclusion has the separately proved [origin-square extension obstruction](physical-fk-frozen-vector-gauge-extension-20261120.md).

## The projective dimension test on fibres

The literal bracket, with its common factor \(i\) removed, is \(p_0 I+\sum_{j=1}^{10}p_j B_j\). The checked spatial matrices \(B_j\) are symmetric, traceless, square to \(I\), and anticommute in distinct axes. Over an algebraic closure of the residue field at any nonzero null momentum, put \(T=\sum p_j B_j\). If \(p_0\ne0\), \(T^2=p_0^2 I\) and trace zero give eigenspaces of dimension 16 for each sign. If \(p_0=0\), then \(T^2=0\), and some spatial \(B_j\) has \(\{T,B_j\}=2p_j I\ne0\). It follows that \(\ker T=\operatorname{im}T\), again of dimension 16. At zero momentum the bracket has rank zero.

At nonzero null momentum, the PBW fibre therefore has a nondegenerate 16-dimensional Clifford part and 16 radical generators. Over the algebraically closed residue field \(k\), the active even-dimensional Clifford algebra is \(\operatorname{Mat}_{256}(k)\): split into eight hyperbolic pairs, act by exterior multiplication and contraction on \(\Lambda k^8\), and use occupation projectors and transitions to obtain all matrix units. Multiplication by the normalized active volume element changes each radical generator into an element commuting with the entire active algebra. The changed radical generators still satisfy the exterior relations. The resulting ordinary algebra is
\[
\operatorname{Mat}_{256}(k)\otimes_k\Lambda_k(k^{16}).
\]
Surjectivity follows by recovering the original generators, and PBW dimensions agree. At zero momentum the algebra is \(\Lambda_k(k^{32})\).

The exterior algebra is finite-dimensional local with nilpotent augmentation ideal. A finite projective over it is free: lift a basis modulo that ideal, split the resulting free cover, and use nilpotence to identify the complementary summand as zero. Morita equivalence then shows that the dimension of any finite projective module over a nonzero null fibre is a multiple of \(256\cdot2^{16}=2^{24}\); at the vertex the unit is \(2^{32}\).

If one of the four actual modules were projective over \(\mathcal D_{\mathfrak p}\) for a central prime \(\mathfrak p\supset(q)\), it would be finite projective over \(R_{\mathfrak p}\) as a summand of a finite free \(\mathcal D_{\mathfrak p}\)-module. It would thus be central free there, of its generic central rank. Its tensor product with the algebraically closed residue field would be projective over the corresponding PBW fibre. Every row of the table violates the necessary dimension divisibility. This tests the tensor fibre of the original module, not the kernel or image of a specialized matrix, which may differ. It proves nonprojectivity at every point of \(q=0\), without any covariance assumption.

Away from \(q=0\), the [invisible and vector projectors](physical-fk-frozen-vector-gauge-extension-20261120.md) have zero cross products. The invisible projector splits \(M\), and their sum splits \(K_{\rm ord}\); the complementary summands identify with the two images. The exact projectivity locus of all four modules is therefore \(D(q)\).

## Infinite projective dimension, not just a nonsplit inclusion

The nondegenerate rank-eleven quadric is irreducible. At its generic point, \(R_{(q)}\) is a discrete valuation ring. All four modules are central torsion-free: the two kernels sit in \(L\), and the two images sit in their ambient free polynomial output modules. They are consequently central free after this localization.

Suppose one admitted a finite projective resolution over \(\mathcal D_{(q)}\). The modules are finite over the central Noetherian ring, so such a resolution could be taken with finite projectives: use successive finite free covers and take the final projective syzygy. All syzygies are again central torsion-free and hence free over \(R_{(q)}\). Reducing the resolution modulo \(q\) preserves exactness because each short exact step has central free quotient. Extending the residue field to its algebraic closure also preserves exactness. This yields a finite projective resolution of the nonprojective module just detected over the nonzero null fibre.

But the top exterior coefficient yields a nondegenerate associative pairing on the exterior algebra: for any nonzero coefficient of a wedge, pair with the complementary wedge in the matching degree and order. This identifies its regular right module with the dual of its left regular module, which is injective since \(\operatorname{Hom}_k(-,k)\) is exact. Finite projectives over it are therefore injective as well. The matrix algebra over it has the same property by Morita equivalence. A finite projective resolution over this fibre splits backwards from its last projective injection and thus can resolve only a projective module. Contradiction.

The right-PBW projective dimension of each of the four actual modules is infinite already at \((q)\). Any finite resolution at a larger central prime containing \(q\) would localize to one at \((q)\), so the dimension is infinite everywhere on the quadric and zero off it. This excludes a finite free resolution globally. In particular the exact ordinary curvature kernel cannot be resolved by a terminating tower of unrestricted free parameter and gauge-for-gauge modules in this category, even allowing noncovariant arrows. The abstractly free vector summand does not eliminate the invisible summand that causes this obstruction.

The regular composed physical map \(E F_{\rm ord}\) has the same obstruction. The [selected equation operator](physical-fk-global-normal-torsion-filtration-20261120.md#2-higher-torsion-layers-are-inherited-not-new-physical-modes) is injective on the polynomial ambient curvature module, so the regular kernel is identical and the regular image is isomorphic as a right-PBW module. This does not identify the kernel after reduction modulo \(q\).

## Central support of the extension classes

For each natural kernel inclusion into \(L\), the associated extension is killed by \(q^9\): the corresponding projector multiplied by \(q^9\) maps \(L\) regularly into the kernel and restricts there to \(q^9 I\). A central multiplier annihilates the extension precisely if its action on the kernel extends to such a retraction with that multiplier, by the connecting map of the short exact sequence. No multiplier outside \((q)\) can do this, since it would be a unit at \((q)\) and yield a local split. Thus the radical of each extension's central annihilator is exactly \((q)\); this does not compute the exact ideal or the least power of \(q\) that kills it.

This result concerns the ordinary source kernel and image before specializing the physical equation complex. It does not identify new physical polarizations, repair the independent matter gauge arrows, or determine an unrestricted common-parent theorem. The independent exact [bracket and rank receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-ordinary-projective-locus-20261120/exact.json) checks the literal input and divisibility; the argument above supplies the resolution obstruction.
