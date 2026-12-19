# All exterior cutoffs of the continuous matched pair fail the single-crossing test

**Result.** For every exterior cutoff \(0\le d\le16\), the continuous \(D=M_t\) first module \(M_d\), doubled by its actual transported Ward dual, fails the matched analytic simple-crossing test for one reduced physical line. This holds with real compatibility of the analytic link or with a single compact exchange having eight fixed and eight reversed radical labels. No locality of the bounded kinetic is used. The difference between the real and compact-only assumptions matters for the pair-closure degree bound, but leaves no exceptional cutoff after the central Ward test.

## 1. Common charts and uniform degree bound

Use the [truncated pair conventions](p05_full32_truncated_dual_central_obstruction-20261203.md), with \(\mathfrak D q=i(\Pi q)^\top\), \(\mathfrak D^2=1\), and the even perfect cross reference. Reality here means the actual analytic link \(K\mathcal X\subset V\) is real, not just that the charges can be expressed by real matrices. The alternative is that the link is covariant under the stated compact involution. In either case the normalized-pair index argument for a reduced colength-one simple crossing forces its central kernel line into the closure of the actual word \(q_vq_w\) for each available orthonormal pair. In the real case all pairs are available by conjugation. In the compact case fix \(v\) in the positive eigenspace and take \(w\) in the negative eight-space, so the involution reverses the word. The actual opposite transport changes a physical pair by a scalar \(-1\); the Ward action on the dual is the transpose of the opposite word, with the parity and order signs cancelling. No closed-range assumption on the word is needed. Closed range of the kinetic is part of the physical single simple crossing.

Fix this one \(v\) throughout. The common \(q_v\)-chart on \(M_d\) uses \((x,y)\mapsto(x,0)+q_v(y,0)\). For \(d\ge1\), put \(U_0=v^\perp\) and split the coefficient space on each chart slot into long \(\Lambda^{\le a}U_0\) and short \(\Lambda^{\le c}U_0\), where
\[
 a=\min(d,15),\qquad c=\min(d-1,15).
\]
The short factor represents one \(v\)-occupation. As before the common shear \(F(p,z)=(p+Jz,z)\), \(J=\sum_j\varepsilon_j T_j\), \(T_j=\gamma_v\gamma_j\), gives on the first module
\[
 B_w^M=D\Gamma\,\operatorname{diag}(\iota_w,-\iota_w),\qquad
 T_w^M=\begin{pmatrix}T_w&[T_w,J]\\0&T_w\end{pmatrix}.
\]
These follow from \(\{\iota_w,J\}=T_w\) and hold at the top cutoff since \(J\) takes short degrees to allowed long degrees. On \(\mathfrak D M_d\) use the transpose-compatible chart after this same shear, so \(B_w^N=i(B_w^M)^\top\Pi^\top\) raises exterior degree by wedge with \(w\), up to invertible degree or Clifford signs, and \(T_w^N=(T_w^M)^\top\). Its diagonal preserves exterior degree and its off-diagonal from long to short is a sum of single exterior contractions \(j\) with Clifford coefficient matrices.

Write a common radical-null vector across the doubled module in the lower \(q_v\)-slot as \((0,\beta)\), \(\beta=(\beta_M,\beta_N)\). The first part is a combination of long and short vacua in the sheared coordinates: the upper source vacuum fixes the short vacuum and its forced lower one-form is accounted for by the shear; the independent lower vacuum contributes the long vacuum. In the unsheared coordinates \(\beta_M\) has exterior degree at most one. The dual part has only top long or top short degree, since \(D\) is injective and a truncated form killed by every wedge lies in the top degree of that block.

The physical word has sole block \(B_w\) into the lower chart slot. On the dual, the closure of its image therefore consists of coefficients divisible by \(w\) in each exterior block. These are literal closed subspaces in the common chart: the finite internal wedge is onto that subspace and multiplication by \(t\) has dense range. Intersecting over a fixed orthonormal family of \(m\) available \(w\)'s requires an exterior factor of degree \(m\), the wedge of the entire family. Thus:
* **Physical real link:** \(m=15\). The dual part vanishes for \(d\le14\), only long top can remain for \(d=15\), and both blocks can enter the bound for \(d=16\).
* **One compact exchange only:** \(m=8\). The dual part vanishes for \(d\le7\), only long top can remain for \(d=8\), and both blocks can enter the bound for \(d\ge9\).

These are support bounds on pair-compatible lines, not examples of a kinetic or a claim that the listed high spaces survive all constraints. For \(d=0\) the physical pair at zero vanishes and the closure condition already excludes any line. For \(d=1\) the first-module image of \(B_w^M\) has no short component, so pair closure kills the upper-vacuum contribution. Only a long vacuum can then remain, and the dual bound kills the dual part.

## 2. Transfer of the degree-four proof for \(d\ge4\)

For the first module, return to the unsheared chart to use \(H_w=\Gamma\varepsilon_w\) and \(L_w=D^{-1}B_w\) on the internal factors. For orthogonal labels in \(U_0\), \(\{L_i,H_j\}=\delta_{ij}\) on the needed degrees. The common-null coefficient \(\beta_M\) has degree at most one. The three homotopies on it therefore reach at most degree four, admissible at every \(d\ge4\); the needed anticommutators do not use creation beyond that. For three distinct available labels \(k,u,w\), the preimage \(t^{-3}H_kH_uH_w\beta_M\) on a positive cutoff proves \(\beta_M\in\overline{\operatorname{im}(B_w^M B_u^M B_k^M)}\). Meanwhile \(B_k^M B_u^M T_w^M\beta_M=0\) in the unsheared chart because two contraction blocks lower beyond its degree. Changing back by the common shear preserves both statements.

For the dual part, the simultaneous pair bound supplies divisibility by those same three labels. Contracting them gives triple-word preimages on positive cutoffs, with the inverse scalar, parity and Clifford factors and a factor \(t^{-3}\). Thus \(\beta_N\) lies in the corresponding triple-word range closure. From its top long and short degrees, \(T_w^N\) either stays at top or moves long top by one contraction to short degree \(a-1\), which is at worst one below the short top \(c\). Two \(B^N\) blocks raise past that cutoff, so \(B_k^N B_u^N T_w^N\beta_N=0\).

Combining across the doubled coefficient space, the exact Ward identities for \(K=\left(\begin{smallmatrix}A&0\\ C&A\end{smallmatrix}\right)\) and \(A\beta=0\) give
\[
 B'_kB'_uB'_w C\beta=-A B_k B_u T_w\beta=0.
\]
Here \(B'_kB'_uB'_w=i(B_w B_u B_k)^\top\Pi^\top\), and parity preserves the pertinent range. The triple-word closure therefore implies \((C\beta)(\beta)=0\). Actual matched closed range gives \(\operatorname{im}A=\operatorname{Ann}(\beta)\): the first target covector is the one acting on the lower source slot. Hence \(A\eta=-C\beta\) for some \(\eta\) and \(K(\beta,\eta)=0\), independent of \((0,\beta)\). This transfers the degree-four proof even for mixed candidates, not just for vectors entirely in the first summand.

## 3. Common-shear argument at the shorter cutoffs

There is also a uniform one-block evaluation, which avoids the degree-four requirement and makes the small cutoffs explicit. Among at least three available \(w\)'s fix one \(w\). Choose a positive-cutoff preimage \(\xi_\epsilon\) of \(\beta\) under \(B_w\). In the first module use long and short \(w\)-one-forms for their respective vacua, with the signs and \(t^{-1}\) dictated by \(D\Gamma\) and \(-D\Gamma\). For \(d=1\) only the long one-form is needed because the short vacuum has already been eliminated. In the dual take the contraction by \(w\) of the divisible coefficients, with inverse phase and \(t^{-1}\), so their factors for all other available labels are preserved. These preimages give
\[
 B_w\xi_\epsilon=\mathbf 1_{[\epsilon,1)}\beta,\qquad
 B_i\xi_\epsilon=0\quad\text{for all other available }i.
\]
The first-module \(T_w^M\beta_M\) in the sheared chart is long and short vacua and long one-forms. Each component lies in the closure of some \(\operatorname{im} B_i\) with \(i\ne w\): choose \(i\) not equal to its one-form label and wedge with \(i\) on a cutoff. This requires at most long degree two and short degree one. At \(d=1\), \(T_w^M\) on the remaining long vacuum has only long degree zero, so long degree one suffices. On the dual, the diagonal of \(T_w^N\) preserves all the available wedge factors. Each off-diagonal term can lose at most the single factor it contracts, so that term lies in the closure of \(\operatorname{im} B_i\) for a remaining available \(i\ne w\). The inverse on cutoffs is a contraction and stays within the cutoff. Thus the reasoning also covers arbitrary mixing and high cutoffs.

Ward \(A B_i=B'_i A\), evaluated on \(\xi_\epsilon\), now shows \((A T_w\beta)(\xi_\epsilon)=0\) component by component, regardless of whether \(A\) preserves the two summands. Applying \(B'_w C\beta=-A T_w\beta\) to the same \(\xi_\epsilon\) shows \((C\beta)(\mathbf 1_{[\epsilon,1)}\beta)=0\), up to the invertible parity phase on the homogeneous line. It follows again that \(K(\beta,\eta)=0\) for some \(\eta\), independent of the proposed kernel. This closes \(d=1,2,3\); together with the zero word at \(d=0\) and the degree-four transfer, no integer cutoff remains.

The exclusions concern this fixed internal charge model with its actual transported dual and the matched closed-range simple-crossing contract. The argument uses a common block shear and the fact that its \(T_w\) off-diagonal changes exterior occupancy by at most one. A genuinely different next category would change that structural charge action or the source/kinetic comparison, or remove the availability of a common family of at least three exchanged pairs. Changing \(d\), the scalar weight profile, or bounded nonlocal mixing within this family does not address the obstruction.
