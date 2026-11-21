# Degree-14 vector parent: the scalar unit reduces to the transverse invariant contraction

Date: 2026-10-31. This is a generic-null DVR reduction and a completed longitudinal exclusion. It is not a physical-head or irreducibility result.

Let O be the split generic-null DVR with uniformizer s=p^2, U its regular scalar source, and L: V tensor U -> U the sealed degree-14 vector operator. Let C_sigma=ker M_sigma intersect ker N_old and I_sigma=Ftilde(C_sigma), where Ftilde=Fhat120/115075344384000. The new vector source is the full preimage C'_L=L^-1(C_sigma), and its image is I'_sigma=Ftilde L(C'_L). Both sign branches are retained. For the low-type calculation, pass to the active-Q Morita multiplicity K=S_D tensor S_rad tensor S_rad*. The operators commute with active Q and induce maps on K. All isotypic ranks and projectors below refer to K, not to the raw Spin(9) isotypic subspaces of U.

## 1. Why the source constraints drop out of this one test

The prior exact low-type theorem proves that M_sigma and N_old vanish identically on the entire Spin(9) scalar isotypic submodule K_1 over O, not only on one selected scalar vector. The fixed null curve and vector operator are Spin(9)-equivariant. Every Spin(9)-singlet input in V tensor K therefore maps into K_1 and automatically belongs to C'_L. Conversely, only singlet inputs can contribute to the scalar projection of Ftilde L. This is an isotypic statement over the integral DVR; it does not replace the full source by a pointwise null kernel.

The complete reduced singlet input space has rank 64 and two pieces:

- longitudinal: the two trivial vector polarizations v1 and w1 tensored with K_1, of rank 28;
- transverse: the canonical 9 tensor 9 to 1 contraction applied to all 36 multiplicity copies in K_9.

Thus the scalar test needs no explicit M_sigma or N_old matrix, but it does need the complete transverse K_9 coordinate map. A sampled transverse vector is not sufficient without the invariant contraction and its normalization.

## 2. Exact unit criterion

The saved 14-dimensional scalar compression has Ftilde(s)=m(s)h(s), where m is the primitive original image generator and h is a primitive row. Its leading term is

    Ftilde14(s) = s^3 u_13 v_3/16 + higher powers,

with v_3 the exact N=3 covector. The source preimage b has N=3, and the saved factorization gives Ftilde b=m. Therefore the image of the new scalar line maps onto the original intrinsic scalar line I_sigma/sI_sigma if and only if

    v_3 P_1 L(0) : (V tensor K)^Spin(9) -> Q

is nonzero. Here P_1 is the integral scalar isotypic projector in the bound Morita convention. If the row is zero, every new scalar image is in s times the old scalar image line. If nonzero, a source input produces a unit multiple of m. This criterion concerns the map to the *old* intrinsic scalar fiber. It does not by itself identify the entire new intrinsic fiber or the incoming odd-16 action.

## 3. Longitudinal part is zero

The exact [longitudinal receipt](../results/direct_splitting_grade14_longitudinal_scalar_20261031/receipt.json), SHA-256 facb266eee40cf075c850532bebdf5a70f73480f8eccca03ac0ada72dab7d7e6, checks the physical v1 and w1 null PBW series against the sealed 935/Fock matrix and scalar-14 basis. At s=0, L_v1 has only active D generators. Its full 256 by 256 active matrix is supported on the even Fock block and annihilates the physical128 first-factor states. The unique N=3 scalar source b lies entirely in basis patterns whose first factor is physical128. Since L_v1 preserves radical degree at s=0, it cannot feed v_3 from any other scalar degree.

At s=0, every L_w1 PBW term has exactly two radical D generators. These act by exterior multiplication and raise radical degree by two. The 14-scalar source has no N=1 eigenspace, while its N=3 eigenspace is one-dimensional. Thus L_w1 cannot feed v_3 either. The receipt checks the N=1 and N=3 ranks at two primes and checks N b=3b exactly.

Consequently the entire longitudinal part of v_3 P_1 L(0) vanishes. This is stronger than testing one favorable scalar vector and does not depend on source-constraint relaxation.

## 4. Remaining scalar gate

Only the radical-degree N=2 part of the transverse vector source can feed the N=3 scalar row at s=0: every transverse null operator has exactly one radical D generator and therefore raises N by one. The complete reduced multiplicity space K_{9,N2} has **one** vector9 copy. Indeed Lambda^2(16)=36+84, and among (44+84|128) tensor (36+84), the only vector9 channel is the contraction Lambda^3(9) tensor Lambda^2(9) -> 9. An independent B4 Weyl-character calculation confirms multiplicity one. Thus the complete transverse unit criterion reduces to one normalized nonzero generator of K_{9,N2}, followed by one invariant contraction with the nine transverse L columns.

An exact [canonical source receipt](../results/direct_splitting_grade14_canonical_k9n2_20261031/receipt.json), SHA-256 `36610ab65591c208ed983131f22aff42b9d92c39d1f2c5347a1f33768261356e`, now supplies a nonzero generator without using the corrected-null-rotation candidate. It constructs the radical 36 from the upper 16 spinor labels with the invariant bilinear H=C Gamma(w1), couples it to the physical 84 by the three-form/two-form contraction, and verifies rank 36, vector rank 9, and all 36-generator by 9-vector Lie covariance equations. Each screen-vector source has 224 nonzero coordinates. This closes the spanning-generator prerequisite for K_{9,N2}. The older candidate xi_i=P_N2 j_i(1)b remains unproved nonzero and is not used in this gate.

With that nonzero normalized generator, compute the complete Spin(9)-invariant transverse contraction

    v_3 P_1 L_perp(0) : (9 tensor K_{9,N2})^Spin(9) -> Q.

A nonzero exact value retains the old primitive scalar in the new image. An exact zero on a **proven spanning** generator eliminates that old scalar unit for this vector parent under the stated preimage construction. It does not identify the entire new intrinsic fiber, settle the incoming odd-16 action, or exclude other parent classes.
