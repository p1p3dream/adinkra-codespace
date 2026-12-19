# A normalized six-charge word excludes the first truncated upper-component candidate

Work on the same normal trait, with multiplication by t on L²((0,1),dt), but restrict the independent exterior slot to degrees 0,1,2. Contractions preserve it. The sixteen active charges are spectators in the even words below. The tested first-summand null vector has upper x=t times the Clifford identity, lower vacuum zero, and the forced lower one-form. More generally allow any common-null vector with nonzero upper part in this summand. Assume the same actual opposite transport, strict bounded holomorphic charges and matched Fredholm kinetic with exactly one simple reduced zero as in the [elementary-link proof](p05_full32_fredholm_word_crossing-20261203.md). The conclusion is a crossing obstruction, not a central-kernel-only statement.

**1. A stronger necessary boundary condition.** Take six different orthonormal radical directions S. Select them as eigenvectors of the archived compact Spin(9) involution with eight positive and eight negative directions, with five positive and one negative. The involution reverses the entire word. Write r for the two-slot matrix with r²=delta, and put
[
 a_i=\gamma_i\Gamma\iota_i,quad a=\sum_{i\in S}a_i,quad M=\prod_{i\in S}\gamma_i .
]
The original charge is gamma_i times (r+t a_i). For i different from j, a_i commutes with gamma_j. The a_i are square zero and commute with one another, since the two Clifford factors anticommute and so do the contractions. Hence the six-word in the selected order is exactly
[
 W=M\big(r^6+t r^5a + (t^2/2)r^4 a^2\big).
]
Terms with three contractions vanish on the *whole truncated source*. Thus T=W/delta² is a bounded analytic operator even at zero, and T²=-delta² from reversal of six anticommuting charges. On the actual transported dual the word is a phased transpose, so divisibility holds there as well. It also holds on the direct sum with that dual. This cancellation is not valid on the untruncated exterior factor.

For clarity, the elementary-link argument needs no new assertion about spectral closures. After active extraction let L be the germ image of the putative kinetic in its target V, with V/L a single residue line. Ward intertwines T: for a six-word the fifteen parity crossings and fifteen order reversals cancel in the transpose identity, and division by the common parameter delta² preserves it. Both lattices are stable under T. For I=T/delta, set H(X)=X+IX; its two eigenprojections at eigenvalues ±i split H(X). Multiplication by delta identifies H(X)/X with the actual central image of T. The kernel/cokernel sequence for L inside V gives the algebraic index of the kinetic restricted to those images as 1 minus dim(H(V)/H(L)). Each eigenprojection contributes zero or one dimension; the compact involution exchanges them, so the index is odd. In the matched case the same index is
[
 \dim(\ker K\cap\operatorname{im}T_0)-
 \dim(\ker K\cap\overline{\operatorname{im}T_0}).
]
Indeed the dual word is a nonzero multiple of the opposite transpose, and transport identifies the two physical word images up to a sign. The cokernel calculation in section 4 of the elementary-link proof applies verbatim. The reduced line must therefore lie in the closure of the central image. No bounded inverse of a nonclosed word is used.

**2. An explicit closed relation violated by the physical candidate.** On any input (z,h), the central output (x,y)=T(0)(z,h) in the original slots is
[
 M^{-1}x=(t^2/2)a^2z,qquad
 M^{-1}y=t a z+(t^2/2)a^2h .
]
Since a³=0, every output satisfies
[
 t a M^{-1}y=2M^{-1}x.
]
This relation is bounded and linear, so it holds on the norm closure as well. But on a common radical-null (x,y) one has t iota_i y = -Gamma gamma_i x, hence t a_i y=-x for each i. The even six-volume M anticommutes with every a_i in S. Consequently the left side on this null vector is **6** times M^-1 x, not 2 times M^-1 x. Over the reals or complexes this forces x=0. The arbitrary lower vacuum part drops out. In a direct sum the first-coordinate projection is bounded and commutes with the blockwise word, so adding a dual summand or mixing summands in the kinetic cannot repair a nonzero x in the original summand.

The x=t candidate still passes the original two-word nonimage condition: its one-form component admits the one-wedge homotopy in exterior degree two and beta/t is not square integrable. It fails this *different six-charge test*, even before any kinetic fit. We have not excluded all reduced lines with x=0 in the doubled module, nor a closed-range central form without a simple normal crossing. This proof does not construct a full off-shell representation.
