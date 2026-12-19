# P05: polynomial reciprocal for the Dirac-dressed quadratic row

This tests exactly one new ordinary row: apply the [native Dirac kinetic](https://arxiv.org/pdf/hep-th/0011066v2), Eq. (3.19), to the previously fixed dilatino and matter-gaugino variations. The result \(E_i=K_D a_i\) is quadratic, not the cubic row excluded by the [origin test](p05_doublet_euler_dressed_ward-20261202.md). The native Dirac operator is used to define the row, not added as a propagating kinetic term.

## The literal polynomial factorization and reciprocal

Work at \(p_7=0\), over the five external momenta before specializing. For a curvature \(X=p\wedge U\), Clifford multiplication gives
\[
 \not p\,\gamma(X)=\gamma(p\wedge X)+\gamma(\iota_{p^\sharp}X)
                  =\gamma(\iota_{p^\sharp}X).
\]
For a scalar gradient the same formula is \(\not p\,\gamma(p\sigma)=p^2\sigma\). Thus \(\not p\,a_i\) is a constant row on the old form Euler symbol, not merely an expression that happens to vanish on the cone. The coefficients use the original ordered old components and the unchanged frozen source dictionary.

The archived three-form equations have the metric already on the **output rows**: the raw symbol is \(M_3\iota_{p^\sharp}(p\wedge-)\), where \(M_3\) is the diagonal Lorentz pairing on ordered triples. All 15 quadratic coefficients of that identification and the absence of metric/form mixing on the slice are checked. If \(V\) is the positive signed form inclusion, pairing with \(V_-=\bar V\) gives \(K_+=V_-^{\mathsf T}K_{\rm raw}V\) in raw notation. Equivalently the signed form Euler endomorphism is multiplied by the invertible constant pairing \(V_-^{\mathsf T}M_3V\), of rank 44. The opposite paired bosonic symbol is \(K_-=K_+^{\mathsf T}\).

On the native target, use the pinned spinor bilinear \(C_{\rm nat}=-iJ_{\rm frame}\) and the antisymmetric doublet pairing. Put \(S=\epsilon\otimes C_{\rm nat}\). In the four dilatino/gaugino blocks the kinetic pairing is proportional to \(-\operatorname{diag}(S/3,S,S/3,S)\), since the frozen dilatino coordinate is \(\chi'=\sqrt3\,\chi\). The conjugate charge-frame transport \(T=F_{\rm frame}^{-1}\bar F_{\rm frame}\) is used in each opposite-weight pairing; the checker verifies \(T\bar\Gamma^a=-\Gamma^aT\) on the doublets. In particular the paired odd symbol at the opposite weight obeys \(K_{D,-}(p)=-K_{D,+}(-p)^{\mathsf T}\), with the first-order sign included.

These contractions yield constant matrices \(L_{i,\pm}\) with \(E_{i,\pm}=L_{i,\pm}K_\pm\) on the actual old form complex. The other old boson rows vanish. Therefore the forward rows annihilate the actual old input gauge, without choosing a time section or dividing by \(p^2\). In the independent auxiliary \((\eta,\lambda)\) coordinates use the constant, nondegenerate evaluation pairing with blocks \(0,I;-I,0\) between the signs. In the Ward convention \(K_B b_i=-f_i^\dagger K_Y\), the new ordinary boson return is
\[
 b_{i,+;B Y}=(0,-L_{i,-}^{\mathsf T}),\qquad
 b_{i,-;B Y}=(0,-L_{i,+}^{\mathsf T})
\]
in the \((\eta,\lambda)\) order. Both are constant maps into raw old form potentials. The factorization and reciprocal identities are checked coefficient by coefficient for all eight charges and both signs, 240 checks of each kind. This exhibits a regular algebraic reciprocal; it does not solve the other Ward blocks.

## Leading mixed-bracket test at pure time

On the actual \(44|80\) old quotient, retain the 32 active added odd rows \(E_i(e_0)\); the independent dual slot is silent on the ordinary bosonic section. For each row of an auxiliary-boson output, solve simultaneously
\[
 D_iF_j+D_jF_i+P_i E_j+P_j E_i=0 .
\]
Here \(D_i\) is the order-one coefficient of the return from old fermions and \(P_i\) is the degree-zero return from the active new odd space. This is one row problem on 896 unknowns, with 1,584 constraints. Both split primes 65521 and 65537, in both embeddings of \(i\), give rank 800. The recovered 96 kernel vectors have an identity block in the free coordinates and substitute to zero over \(\mathbf Q(i)\) on the entire matrix, so they exhaust the characteristic-zero solution space. The projected rank is **62 on each \(D_i\)** and 32 on each \(P_i\). Thus no individual \(D_i\) projection falls below the necessary rank 36.

This is a pass of the mixed-row screening condition, not strict closure. It neither realizes a common auxiliary-boson Hessian nor solves the Ward-linked old odd square, the other mixed blocks, or the auxiliary translation equations. The fixed reciprocal has rank 26 for each charge in its nonzero slot, but the ordinary forward row hits only the slot whose constant return is zero: this rank is not a rank of an actual odd-square repair. The next gate must use the same row tuples with their Ward-linked partners. No native Dirac waves have been appended, and no finite-tilt or full 11D claim follows.

[Checker](../../../scripts/offshell11/p05_doublet_dirac_quadratic_ward.py) and [receipt](p05_doublet_dirac_quadratic_ward-20261202.json). Receipt SHA-256: c83480499c1af48c8d3135e269c805ad6b4e1aab5f4debc9be3f5d2443339636 (byte-identical local replay).
