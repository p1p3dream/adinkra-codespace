# Degree-14 vector-parent null-Clifford gate

Date: 2026-10-31. This is a conditional algebra audit, not a computed rank certificate.

Let \(\mathcal O\) be the split generic-null DVR, with uniformizer \(s\), residue field \(k\) of characteristic different from two, and \(A=\operatorname{Cl}_{\mathcal O}(S,Q_p)\). Assume \(A\) is finite free over \(\mathcal O\) with the standard Clifford PBW basis. For the eleven components of

\[
L_{14}(v)=\operatorname{Weyl}\!\left(\iota_{935}\bigl(\operatorname{STF}(v p^3)\bigr)\right),
\]

write \(\ell_i=L_{14}(e_i)\in A\) and define the regular-source map
\(L:V\otimes_{\mathcal O}A\to A\) by \(L(e_i\otimes u)=\ell_i u\). The multiplication **orientation matters**: \(\operatorname{im}L=\sum_i\ell_i A\) is a **right** ideal. It is not \(\sum_i A\ell_i\).

## Full-rank implication

At \(s=0\), suppose the Clifford quadratic form has a 16-dimensional radical \(R\), and its nondegenerate quotient has rank 16. The ideal \(J=(R)\subset A_0=A/sA\) is nilpotent, and \(A_0/J\cong\operatorname{Cl}_{16}(k)\cong\operatorname{Mat}_{256}(k)\) after the stated splitting. Let \(\bar\ell_i\) be the eleven projected matrices. Then

\[
\operatorname{rank}_k[\,\bar\ell_1\ \bar\ell_2\ \cdots\ \bar\ell_{11}\,]=256
\quad\Longleftrightarrow\quad
\sum_i\bar\ell_i\operatorname{Mat}_{256}(k)=\operatorname{Mat}_{256}(k).
\]

The matrix is \(256\times(11\cdot256)=256\times2816\). Each term \(\bar\ell_i X_i\) has columns in \(\operatorname{im}\bar\ell_i\), while its columns can otherwise be chosen independently. This proves the displayed equivalence and fixes the right-ideal orientation. A test for \(\sum_i A\ell_i\), or for right-multiplication operators on a dual module, instead needs the corresponding row-space/transpose criterion.

Full rank gives \(1=\sum_i\ell_i u_i+j\) in \(A_0\), for some \(u_i\in A_0\) and \(j\in J\). Since \(J\) is nilpotent, \(1-j\) is a unit. Right-multiplying \(1-j\in\sum_i\ell_i A_0\) by its inverse shows \(\sum_i\ell_i A_0=A_0\). The \(\mathcal O\)-module \(M=A/\sum_i\ell_i A\) is finite, and \(M/sM=0\). Nakayama therefore gives \(M=0\), so \(L\) is surjective over this DVR. Equivalently, \(1=\sum_i\ell_i r_i\) for coefficients \(r_i\in A\). This identity also makes \(\sum_i\ell_i U=U\) for any **left** \(A\)-module \(U\), because \(u=\sum_i\ell_i(r_i u)\).

Thus full rank excludes any local \(s\)- or \(q\)-torsion cokernel for this regular-source map at the split generic-null point. It does **not** give a global polynomial right inverse over the unrestricted momentum ring, nor does it control exceptional momentum strata outside this localization. A numerical rank at one null momentum needs a valid transport to the generic null point, or a nonzero generic minor, before this conclusion can be applied there.

## Constrained-image boundary

Let \(C_\sigma\subset U\) be an existing constrained source, and let \(F:U\to T\) be the curvature map. If the vector-parent constraint is defined as the full preimage

\[
C'_L=L^{-1}(C_\sigma)\subset V\otimes U,
\]

then surjectivity of \(L\) gives \(L(C'_L)=C_\sigma\) and hence \(F(L(C'_L))=F(C_\sigma)\). **Only under this precise preimage definition** is the constrained image unchanged automatically. If the proposed vector-parent equations select a smaller or different submodule of \(V\otimes U\), surjectivity on unrestricted \(U\) does not establish equality of constrained images. Another sufficient condition for \(L(V\otimes C_\sigma)=C_\sigma\) is that \(C_\sigma\) be stable under all the right-inverse coefficients \(r_i\) and under every \(\ell_i\), for then the identity \(1=\sum_i\ell_i r_i\) restricts to \(C_\sigma\). The actual source constraints must be checked; this stability is not implied by their notation.

## If the projected rank is deficient

If the horizontal rank is \(r<256\), the semisimple quotient of the null-fiber cokernel has dimension \(256(256-r)>0\). The regular-source \(L\) is therefore **not** surjective at the residue fiber or over the DVR. Radical terms cannot repair a deficient semisimple quotient. This does not show that \(F\circ L\) has a smaller image: \(F\) may kill the missed directions, and a specified constrained image can still coincide with the old one. It also does not decide the nonnull generic fiber, where the null-fiber defect could be torsion supported at \(s=0\). A separate exact image calculation is required for either stronger conclusion.

## Independent audit of the executed rank-128 gate

The exact [null-semisimple receipt](../results/direct_splitting_grade14_null_semisimple_20261031/receipt.json), SHA-256 `7ee2699666a51b5aac87f86918e2d5985365f5b14ba7f120d67f6481a3a2edc6`, reports horizontal rank **128**, not 256. Its source payload SHA-256 `b92510d471176cce0f20c4d2e81a84fce77d05a0332ebe2cf60931ec847e9840` matches the corrected target transport and the sealed 935 join input. Its join report SHA-256 `ffb24d48cd7df8d0799a676bc65d116395b1095c71f8407337b867382b054e27` matches the sealed normalization \(6I_{935}\). The source has 198 terms, all with eight corrected upper-half \(D\) labels. The common nonzero factor six does not affect rank.

The active/radical split is independently pinned by the earlier `null120::gamma_join` check in `cuda/scalar_120_null_symbol_v3.cu`: its 1,024 exact charge-metric comparisons put the nondegenerate active labels at 16 through 31 for \(p=+e_1\). The strengthened gate itself repeats all 1,024 comparisons against the canonical gamma payload, SHA-256 `330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b`. Its Clifford word action is a literal port of the earlier producer's `direct` routine, previously compared against its independent closed word formula on 16,777,216 cases. The frozen vector-weight order is \((+e_1,-e_1,+e_2,-e_2,\ldots,+e_5,-e_5,0)\). Under the corrected \(D\)-basis transport, the eleven \(\operatorname{STF}(vp^3)\) components have first weights 4, 2, or 3 in vector-weight units, hence doubled target weights 8, 4, or 6. A degree-eight target word of those respective doubled weights has eight, six, or seven active upper labels. Thus only \(v=+e_1\) survives the semisimple projection; the other ten contain radical labels, which cannot contract away at null momentum. This zero statement uses weight equivariance and the bound source-to-target transport, not an uncomputed descendant-coefficient guess.

For the surviving 256-by-256 Fock matrix, odd rows and columns vanish exactly and the even 128-by-128 block has 280 nonzero entries. The strengthened receipt gives nonzero even-block determinants modulo 65,521 (`8183`), 1,000,000,007, and 1,000,000,009. An independent Gauss-Jordan elimination modulo 65,521 found all 128 even pivots and no odd support. Exact zero support bounds the rank by 128, while any one nonzero modular determinant proves rank at least 128 over characteristic zero. The horizontal rank is therefore exactly 128. Its semisimple null-fiber cokernel has dimension \(256(256-128)=32768\). The full regular-source \(L\) is proper at the null residue and cannot be surjective over the split generic-null DVR. Equivariance transports this rank along the nonzero complex null orbit in the stated frame. None of these facts alone establishes \(F(L(C'_L))\ne F(C_\sigma)\) or changes the physical low types.

The strengthened receipt replaces two weak initial control labels. It now forms the bit-reversed, untransported highest seed and checks that its semisimple matrix is zero, while the transported matrix is nonzero. It also inserts an odd-block entry and verifies rejection; sign-flip and term-removal controls change the exact matrix. These are useful local mutations, although the bit-reversal control still does not reconstruct every untransported 935 descendant. The rank result rests on the bound join, weight argument, Clifford action, exact support, and modular minors, not on any mutation alone.
