# A global 4,026-column compression of the selected equation map

20 November 2026. The selected curvature equation map admits polynomial central elimination of every constant unit, not just elimination in a local completion. The [universal jet test](physical-fk-frozen-arbitrary-base-universal-test-20261120.md) can use a coefficient module on exactly **4,026 minimal generators**, with a factored presentation of momentum degree at most 18. Separately, the ambient and frozen-source solution dimensions on **all uniform momentum jets** follow in closed form. Neither result constructs the missing independent ordinary gauge map.

## Cancel the constant pivots without inverting momentum polynomials

Let \(S=k[p_0,\ldots,p_{10}]\), with \(k=\mathbf Q(i)\), let \(E:P\to Q\) be the selected equation operator, and let \(E_0=E|_{p=0}\). Give the relative curvature PBW grades by subtracting \(0,1,2\) from the exterior degree in \(G_4,R_\psi,\mathsf R\), respectively. Give each equation-row type its corresponding homogeneous shift. These are the [literal relative weights](physical-fk-frozen-null-generator-line-lifts-20261119.md#the-two-homogeneous-source-packets): for example the metric selector has shift three, whether its input is \(D\mathsf R\) or \(p R_\psi\). The ordinary Riemann differential Bianchi row has shift four. Each term of central degree \(d\) thus takes an input of relative grade \(w\) to an output of relative grade \(w-2d\). All curvature grades lie between \(-2\) and 32; equation grades are at least \(-4\).

Over the constant field choose complements grade by grade, \(P=P_1\oplus P_0\) with \(P_0=\ker E_0\), and \(Q=Q_1\oplus Q_0\) with \(Q_1=\operatorname{im}E_0\); here each summand is extended freely over \(S\). In pivot bases write
\[
 E=\begin{pmatrix} A&B\\ C&D\end{pmatrix},\qquad A=I+J,\qquad B,C,D\equiv0\pmod{(p)}.
\]
Every summand of \(J\) lowers relative grade by at least two. Thus \(J^{18}=0\) over the full polynomial ring, and \(A^{-1}=\sum_{j=0}^{17}(-J)^j\) is regular. Neither invertibility at a point nor a formal Taylor series is being substituted for polynomial invertibility. With the indicated block sizes, the exact cancellation is
\[
 \begin{pmatrix} A^{-1}&0\\-C A^{-1}&I\end{pmatrix}
 E
 \begin{pmatrix} I&-A^{-1}B\\0&I\end{pmatrix}
 =\begin{pmatrix}I&0\\0&E_{\min}\end{pmatrix},\qquad
 E_{\min}=D-C A^{-1}B.
\]
Every entry of \(E_{\min}\) has momentum degree at most \((32+4)/2=18\) by the allowed input and output grades. All its entries vanish at the vertex. The exact [constant-kernel inventory](physical-fk-global-normal-torsion-filtration-20261120.md#4-the-ambient-zero-momentum-fibre-has-exactly-4026-unreachable-directions) gives 2,288, 1,408 and 330 remaining columns in grades 30, 31 and 32. The first figure includes the 1,144 independent metric and 1,144 mixed matter generators of the ambient vertex kernel. The embedding of the remaining variables back into curvature space is
\[
   \iota:P_0\to P,\qquad \iota(y)=(-A^{-1}By,y).
\]
It identifies the two kernels over **any** coefficient module, not just in the polynomial shell ring. The left inverse relation \(HE=qI\) transfers through the same invertible block operations to \(H_{\min}E_{\min}=qI_{P_0}\).

This gives a reduced form of the universal membership problem over \(R=S/(q)\). Its coefficient module is \(\operatorname{coker}(E_{\min,R}^*)\) since the identity block of the transpose cancels. It has exactly 4,026 minimal generators, detected by reduction at the vertex. A scalar \(r\) annihilates arbitrary-base reachability if and only if
\[
               r\iota=F_R L+M E_{\min,R}
\]
with \(L:P_{0,R}\to U_R\) and \(M:Q_{0,R}\to P_R\). The proof is the tautological tensor argument on the smaller coefficient module. In particular only 4,026 independent source **columns** enter this test, but the equality must still be checked in the original curvature target. Dropping the eliminated curvature rows when testing the source would lose constraints. This is a factored construction of the reduced equation map, not an export of its complete coefficient arrays.

## All uniform momentum jets have only last-band solutions

Take \(B_N=S/\mathfrak m^N\), **without** imposing \(q\) as a separate relation. Write each ambient curvature in homogeneous momentum bands. In the ordinary Bianchi and Euler system, each row is homogeneous in central degree zero or one: this includes Ricci and Clifford traces on curvature, rather than the two-derivative equations on potentials. Therefore each band below degree \(N-1\) solves all ordinary curvature equations in the full polynomial ring: neither its constant nor its linear equation rows can be lost to truncation. The [left inverse identity](physical-fk-selected-equation-q-factorization-20261120.md) uses only those ordinary rows, so multiplying that band by \(q\) gives zero in the polynomial ring. Freeness gives zero for the band itself. In degree \(N-1\) all positive-momentum rows are killed and the only remaining conditions are \(E_0\). Thus the full ambient selected kernel is precisely
\[
            \ker E_{B_N}=S_{N-1}\otimes_k\ker E_0.
\]
The [exact frozen image on the same base](physical-fk-frozen-uniform-curled-image-20261120.md) is the top-volume four-form curl subspace of dimension \(165s_{N-2}-55s_{N-3}+11s_{N-4}-s_{N-5}\), with \(s_i=\binom{i+10}{10}\) for \(i\ge0\) and zero otherwise. This yields:

| Jet order \(N\) | Ambient selected kernel | Frozen image | Reachability defect |
|---:|---:|---:|---:|
| 1 | 4,026 | 0 | 4,026 |
| 2 | 44,286 | 165 | 44,121 |
| 3 | 265,716 | 1,760 | 263,956 |
| 4 | 1,151,436 | 10,296 | 1,141,140 |

Both the ambient kernel and its defect are killed by \(\mathfrak m\) on every uniform jet; every transition to a smaller jet is zero. This does not bound the exponent for nonuniform bases by one. The independent null-line dual-number test specifically requires a nonuniform relation and has nonzero momentum multiplication on its defect. These are statements about selected curvature equations and are not counts of ordinary propagating states or of uncurled gauge parameters.

The [replay](../results/fk_eq40_20261031/physical-fk-frozen-selected-vertex-compression-20261120/exact.json) binds the literal assumptions, verifies the grade budget and all 12 archived uniform image dimensions, and checks the exact polynomial cancellation in a control requiring all 18 Neumann terms. The universal membership tests for the actual frozen source remain open.
