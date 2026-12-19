# Shared closure pivots for the \(m=3\) and \(m=4\) raw \(N=8\) slots

1 December 2026. The three shared row contractions are built and normalized. The \(m=3\) covariant symbol basis has not been assembled; there is no joined span verdict.

## Three actual rows, including the active term

Use the same three pure-spinor points, radical wedge output masks, and active highest-dual projections as in the [\(m=4\) closure receipt](scalar-superfield-pure-spinor-raw-n8-m4-columns-20261201.json). Write \(\ell\) for extraction of those rows from the \(b=1\) part of \(d_3\). In the \(m=3\) slot the symbol has three boost components:
\[
 \begin{array}{c|ccc}
 b&0&1&2\\ \hline
 (\#D_A,\#D_R)&(2,5)&(1,6)&(0,7)
 \end{array}
\]
The \(b=1\) closure rows on an output \(y\) therefore have **both** terms,
\[
 \ell(y)=\operatorname{eval}\bigl(d_R y_{b=0}+d_A y_{b=1}\bigr).
\]
The \(b=2\) field output cannot enter these rows directly, but its symbol components still matter for the global null-rotation equations.

The active left Clifford action uses the archived Fock generators \(g_i\), with \(\{g_i,g_j\}=-2c_i\delta_{i+j,15}\), \(c_i=(-1)^{\operatorname{popcount}(i\mathbin{\&}5)}\). The active annihilator and creator signs agree with the [canonical operator contract](constrained-construction-scalar14-operator-coordinate-contract-20260913.md). For each transverse root or Cartan action \(L\) on the Chevalley labels, its spin lift is \(\frac14h^{ij}g(Le_i)g(e_j)\). The replay checks the active Clifford relation on all 65,536 generator-state entries and verifies 49,152 corresponding commutator identities with the roots and Cartans. The actual dual-highest rows in this Fock basis are the covectors at masks \(255\) for 44 and \(63\) for 84, both coefficient \(+1\). Simultaneous lowering gives the two exact source embeddings from the full even active dual into the radical octads, normalized by the same primitive wedge-eight vectors as the \(m=4\) columns; the opposite embedding is zero on each corresponding summand.

For the \(b=0\) term an active Weyl pair contributes \(g_i g_j-h_{ij}\). Its two active slots give a positive sign when the extra radical derivative is moved past them. At a pure point with active label \(a\), the \(b=1\) term on a symbol active slot \(j\) contributes the ordered product \(g(a)g_j\), **not** its Weyl part, since \(d_A\) multiplies the symbol. Contract the corresponding active row through each of the two octad embeddings and wedge to the designated radical 14-label output. The [sparse exact receipt](scalar-superfield-pure-spinor-raw-n8-m3-pivot-rows-20261201.json) stores the resulting covectors on the evaluated symbol coordinates. By source \(44,84\), with the two differential types separate, their supports are:

| Shared row | \(44,d_R\) | \(44,d_A\) | \(84,d_R\) | \(84,d_A\) |
|---:|---:|---:|---:|---:|
| 1 | 130 | 153 | 114 | 86 |
| 2 | 334 | 208 | 330 | 241 |
| 3 | 325 | 218 | 379 | 151 |

Pure-spinor evaluation uses the same verified points and thus respects the actual quadrics. It is only evaluation of three exact row functionals, not a reconstruction of the complete target differential.

## Exact back-substitution through the \(m=4\) columns

Keep the three nonzero \(m=4\) products, in order \(W=(672\times84,128\times44,128\times84)\). The other \(m=4\) product is identically zero. On these columns
\[
 P=\ell W=
 \begin{pmatrix}2&0&0\\0&156&0\\6/5&0&624/5\end{pmatrix}.
\]
The receipt checks both inverse products. For any \(m=3\) product \(y\), compute \(q=\ell y\) with both terms above. The corrected output and its carried \(m=4\) coefficient change are
\[
 y_{\rm corr}=y-W
 \begin{pmatrix}
 q_1/2\\q_2/156\\(5q_3-3q_1)/624
 \end{pmatrix},\qquad
 \Delta c=-P^{-1}q .
\]
This is a regular rational change of coordinates at the fixed null chart and annihilates the three shared rows exactly. It preserves the span comparison against a closed \(v\) modulo actual exacts: \(\ell v=0\) and \(\ell(\operatorname{im}d_2)=0\) since \(d_3d_2=0\), so the eliminated \(m=4\) coefficients in any such equality are forced by the displayed formula. It does not preserve a rank-one operator/input tensor by itself; a later pencil test must back-substitute the carried coefficients. No restriction of all operator columns to \(\ker d_3\) is imposed.

## First missing contraction before a joined result

The remaining input is the actual normalized \(m=3\) **symbol** null-rotation matrix, not the three active or radical output row covectors. Its domain has invariant blocks \(18,19,4\) for \(b=0,1,2\); its two vector-multiplicity target blocks have \(26,14\) rows. The first \(26\times(18+19)\) block pairs
\[
 \begin{aligned}
 (P_{3,0}\otimes\Lambda^2 A\otimes\Lambda^5R)^{\operatorname{Spin}(9)}
 \ \oplus\ (P_{3,1}\otimes A\otimes\Lambda^6R)^{\operatorname{Spin}(9)}
 &\longrightarrow\\[-2pt]
 \operatorname{Hom}_{\operatorname{Spin}(9)}
 (9,P_{3,0}\otimes A\otimes\Lambda^6R).&
 \end{aligned}
\]
It combines \(A\to R\) on an active \(D\) with the **contragredient** \(R^\vee\to A^\vee\) on a radical-dual \(\lambda\). The latter is taken in the mixed cubic quotient \(P_{3,1}\): remove the \(q_{AA}R^\vee\) and \(q_{AR} A^\vee\) blocks together, not just the separate \(b=0\) trace. The \(14\)-row block similarly joins \(b=1,2\). The complete \(40\times41\) matrix has expected rank \(30\) from the [character count](scalar-superfield-pure-spinor-raw-n8-counts-20261201.md), not a measured coefficient rank. Its mixed \(b=1\) source has 1,347,072 raw transverse weight-zero coefficients before the 19 invariant contractions. No normalized invariant tensor basis for that contraction with the pinned null-rotation action is bound in this packet. Without it there are no 11 genuine \(m=3\) operator columns to insert into the now available shared row formulas.

No isolated \(m=3\) verdict is offered. Remaining closure and membership in the actual common quotient were not tested. The [exact CPU replay](../scripts/offshell11/build_quartic_pure_spinor_raw_n8_m3_pivot_rows.py) is byte-identical; no dense \(m=0\) work or GPU job was used.
