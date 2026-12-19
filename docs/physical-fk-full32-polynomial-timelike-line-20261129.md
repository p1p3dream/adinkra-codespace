# A real full-32 polynomial lift on the actual timelike momentum line

29 November 2026. The construction is over \(\mathbb R[t]\) with \(p=t e_0\). It keeps the authenticated old fields, arrows, action and actual line gauge. It is not a Lorentz-equivariant construction over eleven momenta or a result on nonzero null modes.

## The earlier fixed pair does not interpolate at any polynomial degree

In the common polynomial quotient frame of the [minimal paired endpoint test](physical-fk-full32-real-timelike-pair-20261129.md), a diagonal charge would satisfy \(B_a(t)F_a(t)=tI_n\) with \(n=32{,}768\). In the polynomial ring this forces
\[
 \det F_a(t)=c_a t^{r_a},\qquad \det B_a(t)=c_a^{-1}t^{n-r_a}
\]
for \(0\le r_a\le n\). Therefore the two endpoint determinant magnitudes must agree, independent of how high a derivative degree is tried.

For the selected identity-complement pair the oblique shears are unipotent and the coset action is a signed permutation, so \(|\det F_a(+1)|=1\). Exact old determinants in the authenticated quotient are
\[
 \det K_*=-9/2^{185},\qquad \det E_*=3^{64}.
\]
Both complements were assigned identity. The formal adjoint formula for \(F_a(-1)\) then fixes
\[
 \frac{\det F_a(-1)}{\det F_a(+1)}
 =\frac{\det K_B^+}{\det K_F^+}
 =-\frac{1}{2^{185}3^{62}} .
\]
Here \(n\) is even and \((\det F_a(+1))^2=1\). This rules out **all polynomial interpolants of that particular pair**, strengthening the earlier affine-only test. A polynomial unimodular basis change has constant determinant and preserves the test. Independently chosen frames at the two endpoints, rational frames and a changed quotient presentation are different problems. This is not an obstruction to all line lifts.

## A different, compatible pairing gives a polynomial line

Use two copies of the real signed Clifford carrier from the paired endpoint construction. Their common charge action is diagonal between copies, and their invariant real form in each parity is
\[
 {\cal G}=\begin{pmatrix}0&I\\I&0\end{pmatrix}.
\]
The fixed-point carrier dimension is \(65{,}536\) per parity. The extra copy is not an inert count pad: the second copy supplies the old action and cross-arrow pairings.

Write \(u_B,u_F\) for the old coordinate insertions into the same disjoint even and odd seed sets in the first copy. Define full embeddings \(i_B=(u_B,v_B)\) and \(i_F=(u_F,v_F)\). In the second copy:

- Put \(K_*/2\) on the even seed rows of \(v_B\) and zero elsewhere.
- Put \(E_*/2\) on the odd seed rows of \(v_F\). On each signed one-step image \(\Gamma_a u_B\), set the additional coefficients so that \(v_F^{\mathsf T}\Gamma_a u_B=E_*F_a\), where \(F_a\) is the authenticated old \({\rm FB6}_a/6\) at \(e_0\).

The signed one-step images of the even seeds are distinct and disjoint from the odd seeds. Thus these requirements are consistent and the extra rows do not change the old pullback forms. The other cross term \(u_F^{\mathsf T}\Gamma_a v_B\) vanishes on the same disjoint supports. Consequently
\[
 \begin{split}
 i_B^{\mathsf T}{\cal G}i_B&=K_*,
 &i_F^{\mathsf T}{\cal G}i_F&=E_*,\\
 i_F^{\mathsf T}{\cal G}\Gamma_a i_B&=E_*F_a,
 &i_B^{\mathsf T}{\cal G}\Gamma_a i_F&=K_*B_a .
 \end{split}
\]
The last identity uses self-adjointness of \(\Gamma_a\) for \({\cal G}\) and the authenticated old adjoint. Since \(K_*,E_*\) are nondegenerate, their signed orthogonal projections \(P_B=K_*^{-1}i_B^{\mathsf T}{\cal G}\) and \(P_F=E_*^{-1}i_F^{\mathsf T}{\cal G}\) give both old compressions, and their kernels give the actual complementary spaces. The constant inverses of these old timelike forms are only used to choose coordinates; there is no division by \(t\) in a field map.

Let \(\widehat B_a,\widehat F_a\) be the full constant off-diagonal blocks of this doubled Clifford action. On the free part of the line quotient set
\[
 B_a(t)=\widehat B_a,\qquad F_a(t)=t\widehat F_a,\qquad
 K_B(t)=t^2 {\cal G}_B,\qquad K_F(t)=t{\cal G}_F.
\]
The polarized Clifford product is exactly \(2t\delta_{ab} I\) in both parities. The formal adjoint condition uses \(F_a(-t)=-F_a(t)\) and is \(t^2{\cal G}_B\widehat B_a=t^2\widehat F_a^{\mathsf T}{\cal G}_F\), with the other block obtained by formal adjoint. These are polynomial identities. In the old/complement split the old kinetic blocks are exactly \(t^2K_*\) and \(tE_*\), with no kinetic mixing. The auxiliary complement forms vanish at the origin, so this does not reopen the origin-invertible class. At every nonzero \(t\) both complement forms are nondegenerate, so there are no added Euler modes on this particular line.

Within this uniform line ansatz two copies are the minimum compatible with the old indefinite forms. On a single irreducible real full-32 carrier, comparison to the positive invariant signed-permutation metric makes every invariant symmetric form a real scalar times that metric: the Clifford algebra spans the full real endomorphism algebra, whose commutant is scalar. A nondegenerate old indefinite form cannot be the restriction of a definite form. The two-copy hyperbolic construction avoids this specific obstruction. This is not a minimum statement for nonuniform kinetic degrees or arbitrary polynomial jets.

## Restore the actual line gauge, including the origin

On the raw old fields the actual gauge image along this line is \(tG_B^0\oplus tG_F^0\), where \(G_B^0,G_F^0\) are the timelike coordinate gauge subspaces of dimensions 56 and 32. Add these raw coordinate directions back as *old* gauge tails, with zero kinetic blocks there. This gives raw ranks \(65{,}592\mid65{,}568\), not additional propagating or auxiliary quotient counts.

Use lower-triangular old-gauge tails for \(B_a(t)\) and \(F_a(t)\). Their upper right blocks vanish, as in the archived gauge descent. Put the exact archived raw old lower rows on all old input columns, for the constant \(B_a\) and for \(tF_a\); set their auxiliary input columns to zero. The upper left blocks are the doubled maps already constructed. This keeps the full raw old-to-old arrows, not just their timelike projections. It preserves \(tG_B^0,tG_F^0\) and does not alter the action because the tails are kinetic-null. Both polarized raw square residuals have zero upper blocks, and their gauge tails are divisible by \(t\) because every \(\mathcal F_a(t)\) block has a factor \(t\). They are therefore in the **actual** line gauge image, not just its saturation. In particular the old gauge-direction torsion at \(t=0\) was not discarded to infer closure. No field equation is used.

Explicitly, write the lower rows as \((C_{B,a},D_{B,a})\) and \(t(C_{F,a},D_{F,a})\) with upper left \(\widehat B_a,t\widehat F_a\). The even residual's lower left coefficient before multiplication by \(t\) is \(C_{B,a}\widehat F_b+D_{B,a}C_{F,b}+(a\leftrightarrow b)\); its lower right coefficient is \(D_{B,a}D_{F,b}+D_{B,b}D_{F,a}-2\delta_{ab}I\). The odd expression exchanges \(B,F\). On any such coefficient \(r\) the constant right inverse to the coordinate gauge generator at \(e_0\) is explicit: take metric parameters \(\xi_0=r_{00}/2,\ \xi_i=r_{0i}\), three-form parameters \(\Lambda_{ij}=r_{0ij}\) for spatial \(i<j\), and spinor parameter \(\epsilon=r_0\) in its parity. Acting with the genuine gauge at \(t e_0\) on those parameters gives \(t r\). This uses the known polynomial coefficient, not an inverse of \(t\).

The [exact checker](../scripts/fk/seal_component_full32_polynomial_timelike_line.py) verifies the determinant mismatch of the earlier pair, all 1,792,000 signed old cross-pairing cells, the old pullbacks, the authenticated zero gauge-to-transverse blocks and nonzero retained raw lower rows. It reuses the signed Clifford factor and verifies a wrong cross sign is detected. [Receipt](../results/component_euler_action_signature_20261129/full32-polynomial-timelike-line-exact.json).

The [Spin(10) branching and Gram test](physical-fk-full32-spin10-branching-gram-20261129.md) shows that this two-copy carrier cannot keep the physical old little-group types. A different multiplicity representation is needed before lifting from \(\mathbb R[t]\) to the actual eleven-variable polynomial gauge/action module with no extra local modes at nonzero null momentum. This line result does not supply those conditions, irreducibility or the independent frozen F/K construction.
