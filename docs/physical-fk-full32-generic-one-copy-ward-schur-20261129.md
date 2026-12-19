# Any single-copy real timelike quotient fails the authenticated effective kinetic jets

29 November 2026.

The fixed-endpoint determinant obstruction is not the final test of a one-copy line. Even if the endpoint determinant is normalized, **every** minimal generic real full-32 representation on the timelike line has its invariant kinetic formally pulled back from a common scalar multiple of a definite valise. The retained old Schur jets would then be semidefinite, contradicting both authenticated old signatures. This removes the explicit definite-pullback assumption from the [rank-one lattice gate](physical-fk-full32-rank-one-timelike-schur-jet-gate-20261129.md) for minimal real quotients. It still concerns the actual timelike line and a genuine old effective quadratic action, not the eleven-momentum Lorentz or null problem.

## Generic Clifford classification, not an endpoint interpolation

Use the real rational field \(F=\mathbb R(t)\) on \(p=t e_0\); the same algebra applies after extension to \(\mathbb R((t))\). Assume the actual generic field quotient, after any proposed gauge images, has dimension \(65{,}536\) in total and strict odd charges
\[
 Q_aQ_b+Q_bQ_a=2t\,\delta_{ab}I .
\]
This uses the **generic quotient**, not the possibly larger raw fields or the potentially different fibre at zero. Its kinetic is an even formally paired bilinear form which satisfies the Ward identity. Assume its effective old symbol is defined by a stationary lift of the actual retained old quotient coordinates, over the rational or Laurent field, and extends to the required authenticated leading jets.

The [real signed-permutation carrier](physical-fk-full32-real-timelike-pair-20261129.md) gives a standard reference by replacing the even-to-odd arrow by \(tF_a\) and keeping the odd-to-even arrow \(B_a\) constant. Its generators square to \(tI\). The abstract Clifford algebra with these relations is split over \(F\):
\[
 \mathrm{Cl}_{32}(F,t)\simeq\operatorname{Mat}_{65{,}536}(F).
\]
Indeed the \(2^{32}\) ordered products on the standard module are trace-orthogonal. A product for a nonempty set of labels has zero trace, since conjugating by a suitable generator negates it (choose a contained label for even size and an omitted label for odd size). The square of each product is a nonzero scalar times a power of \(t\), so the diagonal trace pairing is nonsingular. This gives \(2^{32}\) independent endomorphisms, the entire matrix algebra, and the Clifford PBW count gives equality. No root of \(t\) is used.

Consequently every generic module of this dimension is rationally isomorphic to the reference as an ungraded module. Its grading can be matched as well. Under any intertwiner the two grading signs differ by an operator commuting with all the charges, hence by a scalar \(c\). As both grading operators square to the identity, \(c^2=1\), so \(c=\pm1\). For the negative choice, use the **parity-reversed** reference with the same valise convention: the constant arrow is from its new odd to new even space, and the reverse arrow has a factor \(t\). With the old block ordering this alternative reference has arrows \(tB_a,F_a\), obtained by conjugating with \(\operatorname{diag}(tI,I)\). Thus one of the two references gives an even rational identification \(U(t)\) with the proposed graded module. There is no assertion that \(U\) is unimodular polynomial, is regular at zero, or preserves any chosen raw representatives.

## Ward rigidity forces the definite pullback

The reference has the canonical invariant kinetic
\[
 K_*(t)=t^2G_B\mid tG_F
\]
with \(G_B,G_F\) definite (identity in appropriate signed-permutation frames). Both grading choices have such a reference by taking the positive form on the new parity spaces. Pull the proposed form to that reference by the **formal** change
\[
 K'(t)=U(-t)^{\mathsf T}K(t)U(t).
\]
In this chart both \(K'\) and \(K_*\) obey \(Q(-t)^{\mathsf T}K+\mathsf P KQ(t)=0\). Put \(C(t)=K_*^{-1}K'\). Substituting \(K'=K_* C\) into the two Ward identities shows
\[
 [C(t),Q_a(t)]=0\qquad\text{for all }a .
\]
The rational matrix algebra is full, so \(C(t)=h(t)I\) for a scalar \(h\in F\), **common to both parities**. Formal even symmetry and odd skew-symmetry imply \(h(-t)=h(t)\). The zero scalar is ruled out if the authenticated old effective action is retained. Hence no generic nonuniform polynomial jet on a single copy can produce a different rational Ward pairing: it can only change the formal frame and the common scalar.

## Stationary old action after arbitrary singular jets

Whenever the auxiliary stationarity problem is solvable for all retained old inputs, choose a rational or Laurent stationary lift in the actual retained coordinates. Poles in that lift are allowed. The effective pairing is its formal pullback, because the auxiliary output row vanishes by stationarity, including a consistent generically singular auxiliary block. Compose the lift with the rational change to the reference. In each parity the normalized retained symbol is then
\[
 \frac{\widehat K(t)}{t^\nu}
     = h(t)\,\Phi(-t)^{\mathsf T}G\Phi(t),\qquad
 \nu=2\ \text{even},\quad \nu=1\ \text{odd}.
\]
For a real Laurent matrix \(\Phi=t^mL+\cdots\) with \(L\ne0\), \(L^{\mathsf T}GL\) is nonzero and semidefinite up to sign. If \(h=t^\ell h_0+\cdots\), the leading order of the displayed normalized symbol is exactly \(\ell+2m\) and the leading matrix is \(h_0(-1)^mL^{\mathsf T}GL\). There is no cancellation because \(G\) is definite. Retaining a nonzero regular leading term at the required old order therefore forces this leading term to be semidefinite, whatever singularities occur in the frame or stationary lift.

The authenticated old timelike quotient forms have inertia \(174,1\) in the even sector and \(288,32\) in the odd sector. Neither can arise this way. The failure is not repaired by normalizing the determinant of a complementary endpoint entry, changing the rational identification at the endpoints, allowing singular even lattices, or introducing nonuniform coordinate jets within the specified minimal quotient. Nor is this a proof over complex bilinear coordinates, where a nonzero leading matrix can be isotropic and definiteness is unavailable.

The changed two-copy polynomial timelike line already gives the authenticated line action in its stated category. Thus **two real generic Clifford copies are the minimum for this old-action timelike requirement**, not merely the minimum in the uniform ansatz. This does not state a minimum after imposing the separate \(\operatorname{Spin}(10)\) constraints, all eleven Lorentz momenta, or the correct null spectrum. Nor does it cover an alternative solution-only comparison without the authenticated effective old symbols.

The [compact exact control](../results/component_euler_action_signature_20261129/full32-generic-one-copy-ward-gate-exact.json) binds the archived paired-fibre and old Schur inputs and checks both grading orientations on a real eight-charge signed carrier. It verifies all 256 trace-orthogonal words and the formal Ward transformation of a singular rational frame. The \(32\)-charge classification and arbitrary-leading-jet obstruction follow from the algebraic argument, not a replay of the 65,536-state endpoint.
