# P05: Joint zero-rank witness on the two high chiral complement blocks

The fixed 260-slot return family passes the bounded rank-four test on \((2,4)\) and \((4,2)\). One common invariant Hermitian zero-polarization correction makes **both \(12\times12\) multiplicity blocks zero** and leaves both forbidden blocks zero. This is stronger than the requested rank-four pass on these two blocks. It does not establish the rank of the other corrected blocks or realize any complement roster.

## Why the projected kernel is complete

Use the existing compact splitting
\[
 T=(\Lambda^2 Q\otimes U)\oplus(Q\otimes L).
\]
Here \(Q\) has dimension eight, \(U\) is the 32-dimensional form space, and \(L\) is the four-dimensional section complementary to the Euler image in the 260-slot quotient. The checker rebuilds the actual compact chart and verifies that neither tested nor forbidden type occurs in \(Q\otimes L\). All four projected blocks, including the two forbidden blocks, therefore depend only on the exterior/Euler restriction of the homogeneous correction.

For fixed form bra and ket, a homogeneous correction on the exterior part has charge coordinates \(C_{il,jk}\). It is already alternating under \((i\,l)\) and \((j\,k)\), and zero polarization says that swapping \(i,j\) negates it. These three transpositions generate all permutations of the four positions. Thus the full exterior restriction is an alternating four-charge tensor. Conversely, every invariant alternating form tensor defines a homogeneous correction on \(T\) by extending it by zero on and against \(Q\otimes L\). Hence no exterior projected directions are lost by using the full alternating family, or by omitting entries involving \(L\).

The actual \(\Lambda^4 Q\) character is
\[
 11(1,1)+3(1,3)+8(2,2)+3(3,1)+(3,3).
\]
The implementation generates every common irreducible contraction of \(\Lambda^4Q\) with \(\bar U\otimes U\), using the actual form multiplicities. The only relevant form types in the four target charts are \(v=(2,2)\), \(t_+=(3,1)\) and \(t_-=(1,3)\). All other form-pair channels evaluate to zero there. Each retained tensor-product channel is represented by the invariant antidiagonal bilinear of the two exact lowering bases. This gives a joint projected matrix of shape \(296\times656\), over \(\mathbb Q(i)\): two tested \(12\times12\) blocks and two forbidden \(2\times2\) blocks.

## Exact projection and joint witness

In each tested block, four copies come from a pure chiral exterior edge with a vector form. The other eight come from mixed-chiral edges with a chiral two-form. The latter eight use the actual factored left-charge-copy, right-charge-copy and form-copy chart. For each chirality, contraction over the spectator charge multiplicity with the inverse positive charge-copy metric gives a \(4\times4\) partial trace of the \(8\times8\) block. All 16 entries of this trace annihilate the entire homogeneous family. These are the only linear restrictions: the two independent 16-entry traces give a rank ceiling \(296-32=264\), and the checker attains it. The forbidden projection has rank eight, so keeping both forbidden blocks zero leaves joint projected rank **256** on the two tested blocks.

The fixed partial traces of the particular Gram are both exactly zero. Solving the **one** joint linear system gives a correction equal to the negative of the particular Gram in both tested blocks and zero in both forbidden blocks. The raw complex solution can be Hermitian-symmetrized without changing any of these four targets.

The final certificate reconstructs the literal 70 exterior-coordinate \(32\times32\) form matrices for that Hermitian correction. It checks 420 generator identities, one for each of the six rotations and 70 exterior coordinates, and reevaluates all 296 projected cells directly in the pinned coordinates. Alternation of the exterior indices gives zero polarization for all charges.

| Isotype | Particular rank | Corrected rank | Corrected multiplicity inertia | Capacity |
| --- | ---: | ---: | ---: | ---: |
| \((2,4)\) | 12 | **0** | \((0,0,12)\) | 4 |
| \((4,2)\) | 12 | **0** | \((0,0,12)\) | 4 |
| \((1,5)\) | 0 | 0 | \((0,0,2)\) | 0 |
| \((5,1)\) | 0 | 0 | \((0,0,2)\) | 0 |

There is no rank-five obstruction on these two isolated blocks. The same correction also acts on other isotypes; no bound or factorization is asserted there. No global nonlinear fit, tilt, or inventory change was run.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_spin4_complement_rank4.py) · [Exact receipt](p05_doublet_carrier_spin4_complement_rank4-20261202.json) · [Projected matrix and joint witness](p05_doublet_carrier_spin4_complement_rank4_matrix-20261202.json).
