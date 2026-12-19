# A minimal real full-32 representation on the paired timelike quotients

29 November 2026. This is a two-parity representation test at \(p=\pm e_0\), following the [failure of the odd-only attachment](physical-fk-gauged-bf-tensor-translation-attachment-20261129.md). It is not a polynomial or Lorentz-equivariant lift.

## 1. A real signed-permutation carrier, not dimension padding

At \(p=e_0\), the authenticated half-translation matrix is \(I_{32}\), so require 32 real odd generators \(\Gamma_a\) with
\[
 \Gamma_a\Gamma_b+\Gamma_b\Gamma_a=2\delta_{ab}I.
\]
The actual old gauge quotients have dimensions \(175\mid320\).

Index the 32 coordinate charges by \(a\in\mathbb F_2^5\) in binary order. The binary Reed-Muller code \(C_{\mathrm{RM}}\) is the space of evaluations of all polynomials of degree at most two in those five bits. Its 16 generator words come from \(1\), the five variables and their ten distinct pairwise products. Every generator weight is divisible by four and every pairwise overlap is even, so the entire code is doubly even and self-orthogonal. The independent rows give dimension 16, hence the length-32 code is self-dual. The checker enumerates every codeword and confirms minimum weight eight.

Let \(e_w\) denote the Clifford monomial in increasing generator order with binary support \(w\). For a code generator \(w_j\), the elements \(e_{w_j}\) commute and square to \(+1\). The right projector
\[
 \Pi=\prod_{j=1}^{16}\frac{1+e_{w_j}}2
\]
has one signed coefficient at each distinct codeword. The left ideal with basis \(e_u\Pi\) for coset representatives \(u\) has dimension \(2^{16}=65{,}536\); disjoint coset supports give independence. Left Clifford multiplication gives signed permutations. The syndrome chart has one parity bit, five linear bits and ten quadratic bits. Generator \(a\) adds the syndrome \((1,a_i,a_i a_j)\). There are \(32{,}768\) states in each parity, and the sign rule is computed from ordered Clifford products, not inferred from unsigned shifts.

This dimension is minimum: in a real nonzero representation the \(2^{32}\) ordered products are linearly independent by trace orthogonality. For a nonempty subset product, conjugation by an included generator gives the negative when the size is even; for odd size use an omitted generator, which exists since 32 is even. Its trace is therefore zero. The pairing of distinct products is zero and their squares have nonzero trace. Thus the square of the real carrier dimension must be at least \(2^{32}\). Each charge generator is an invertible odd map, so the two parities must be equal.

## 2. Both old field arrows are compressed literally

Choose 175 even old seeds and 320 odd old seeds with zero linear syndrome, using disjoint quadratic syndromes \(0,\ldots,174\) and \(175,\ldots,494\). For seeds of one parity, all their one-step images are distinct: the output linear syndrome determines the charge, and inversion recovers the seed. An image can intersect the opposite old seed set only for charge zero (the zero binary point), in which case the quadratic syndrome would agree, excluded by the disjoint choices.

Let \(i_B,i_F\) insert old coordinates at these seeds. Define oblique projections \(P_B,P_F\) by giving identity on the old seeds, assigning the archived \(B_a\) and \(F_a\) columns (with the one-step Clifford signs) on the respective old one-step images, and giving zero on all unassigned states. Thus
\[
 P_B i_B=I,\quad P_F i_F=I,\qquad
 P_B\Gamma_a i_F=B_a,\quad P_F\Gamma_a i_B=F_a,
\]
where \(F_a\) is the authenticated \({\rm FB6}_a/6\) on the timelike old quotient. In these identities the two old gauge coordinate subspaces have first been removed. The actual complementary spaces are \(\ker P_B\) and \(\ker P_F\). On each unseed state the complementary basis vector is the syndrome basis vector minus the insertion of its projected old coordinates. This is a triangular shear, and the representation need not remain a signed permutation in that old/complement-adapted basis.

## 3. Pair the kinetic action and representation at the opposite momentum

In the adapted decompositions choose
\[
 K_B^+=\operatorname{diag}(K_*,I_{32593}),\qquad
 K_F^+=\operatorname{diag}(E_*,I_{32448}),
\]
with exactly the authenticated old nondegenerate forms \(K_*,E_*\), of inertias \((174,1)\) and \((288,32)\). At \(-e_0\) the compatible action forms are \(K_B^-=(K_B^+)^{\mathsf T}\) and \(K_F^-=-(K_F^+)^{\mathsf T}\). For each charge use the full positive off-diagonal maps \(B_a^+,F_a^+\) from the real Clifford carrier and set
\[
 B_a^-=(K_B^+)^{-\mathsf T}(F_a^+)^{\mathsf T}(K_F^+)^{\mathsf T},
 \qquad
 F_a^-=-(K_F^+)^{-\mathsf T}(B_a^+)^{\mathsf T}(K_B^+)^{\mathsf T}.
\]
These equations are exactly the two opposite-momentum action adjoints. The negative-momentum Clifford squares are \(-I\), and the polarized mixed relations follow by transposing the positive ones with these same forms. Because the forms are block diagonal on the actual old and complementary spaces, the negative old compressions are \(B_a\) and \(-F_a\), by \(K_*B_a=F_a^{\mathsf T}E_*\). Those are the archived old values at the negative momentum. No analyticity in momentum or little-group equivariance of the chosen oblique projections is claimed.

The [exact checker](../scripts/fk/seal_component_full32_timelike_pair.py) checks 34,603,008 charge-pair/state relations, detects a changed generator sign, compares 3,584,000 old-compression cells, and replays the 1,792,000 normalized old action-adjoint cells. It never constructs a \(65{,}536\)-square matrix. [Receipt](../results/component_euler_action_signature_20261129/full32-timelike-pair-exact.json).

## 4. The naive affine momentum-line lift fails exactly

The two endpoints do not guarantee a regular solution between them. For the affine interpolant \(Q_a(t)=N_a+tD_a\) through \(Q_a^\pm\), the endpoint equations imply the polarized coefficient of \(t\) is \(2\delta_{ab}I\), but strict line closure separately requires \(\{N_a,N_b\}=0\) and \(\{D_a,D_b\}=0\).

For a single diagonal charge, write \(F=F_a^+\), \(B=B_a^+=F^{-1}\), and \(C_*=F^{\mathsf T}K_F^+F\). The even endpoint anticommutator is
\[
 \{Q_a^+,Q_a^-\}_{B}=(K_B^+)^{-1}C_*-C_*^{-1}K_B^+.
\]
Vanishing would imply \(C_*(K_B^+)^{-1}C_*=K_B^+\). For charge 0 at old even quotient coordinate 0 (metric component \((1,1)\), full field index 11), the checker computes the diagonal of their difference as \(29681/144\), nonzero. It uses the signed permutations, the forward/transpose shears and an exact inversion of only the old 175-dimensional kinetic block. Thus \(N_0^2\) and \(D_0^2\) of this affine interpolant cannot vanish.

The affine calculation itself excludes only affine interpolation. The [polynomial timelike-line result](physical-fk-full32-polynomial-timelike-line-20261129.md) subsequently rules out all polynomial degrees for this particular pairing by a determinant mismatch and constructs a different two-copy compatible line. A full construction must still have coherent Lorentz transformations, an eleven-variable gauge/action lift and no added local Euler modes at nonzero null momentum. No such claim follows from the two actual timelike fibers.
