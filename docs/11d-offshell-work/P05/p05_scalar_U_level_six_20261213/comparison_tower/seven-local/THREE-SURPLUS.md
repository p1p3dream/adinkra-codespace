# Quantitative three-height cycle bound with no tightness assumption

**Result.** In the exact THREE-FACE setup let the top be A tensor B with B=(1 tensor E0) plus (V tensor E1), and let a=dim E0, b=dim E1. Let d_S,d_16 be the multiplicity surpluses in Sym^2 A tensor S and Sym^2 A tensor 16, so their capacities are a+b+d_S and b+d_16. Then the following uniform necessary inequality holds:

    11 d_S + 9 d_16 >= a + 5b.

For a pure scalar spectator (b=0) the proof gives 4 d_S >= a. For a pure vector spectator (a=0) it gives 7 d_S + 5 d_16 >= 5b. No bound or tightness on the alternating next slots is assumed. This is a hand dimension bound, not an assertion that equality is attainable.

## Kernel capacities and transfers

Work over the algebraic closure in characteristic zero. In S tensor V the gamma trace is S and its complement is R=16. Write K,D for the respective forward and indexed-dual multiplicity kernels on the symmetric S slot in E0+E1 and its dual. Write Q,Q' for the two R kernels in E1 and its dual. The usual zero-product capacity inequalities apply on each slot:

    dim K + dim D >= a+b-d_S,
    dim Q + dim Q' >= b-d_16.

The transverse Clifford operator acts on S only. Its R diagonal and both S/R cross blocks within S tensor V are nonzero. For a unit gamma, the normalized trace-to-trace compression is -3/5 times that gamma, since the trace embedding is s -> sum_i gamma_i s tensor e_i and sum_i gamma_i gamma_v gamma_i = -3 gamma_v. Thus the cross blocks are nonzero by compact adjoints and norm (a unit gamma cannot preserve the trace subspace with compression -3/5 times unit). The R diagonal cannot vanish because an invertible gamma cannot send a 16 entirely into a 4. On the scalar spectator the trace-slot diagonal is just gamma. Transfers on repeated copies are identity on multiplicities; the two S-slot diagonal coefficients need not coincide.

Consequently Q and Q' annihilate, and K is contained in E0+Ann(Q'), D in E0*+Ann(Q). Put alpha=b-dim Q-dim Q', so 0<=alpha<=d_16. On these last ambients the S-slot mixed diagonal induces a perfect pairing after quotienting their pure radicals Q,Q', of dimension a+alpha.

On one side write c0=dim(K intersect E0), c1=dim(K intersect Q) with Q inserted purely in E1, and f=dim(K intersect (E0+Q)). Use primed notation on the other side. Put C0=c0+c0', C1=c1+c1'. Three bounds follow:

* Projection onto E1 and its dual gives C0 >= a-d_S-alpha.
* Quotienting the above S-slot pairing by Q,Q' gives dim K+dim D <= a+alpha+C1, hence C1 >= b-d_S-alpha.
* For F=K intersect (E0+Q) and its opposite F', the E0 projections pair to zero because Q,Q' annihilate. Their projection kernels have dimensions c1,c1'. Thus f+f' <= a+C1.

The pure spectator subspace B0=(1 tensor (K intersect E0)) plus (V tensor (K intersect Q)) has dimension c0+5c1 on the chosen side. Its entire symmetric S tensor B0 is killed. This follows directly from the trace decomposition; no statement that all of K splits is made.

## Fixed-label cycles and symmetric-zero preimages

The THREE-FACE cycle argument applies to B0. For independent a0,b0 in A the map s tensor d -> X(a0,s)(b0 tensor d) on S tensor B0 is injective: differentiate against X(b0,u), which kills b0 tensor d, and vary u in the nondegenerate Omega pairing. Both return operators kill the top and the polarized translation reads Omega(s,u) times that top input. The image is alternating in the A pair and killed by both planes of letters X(a0,-), X(b0,-), by anticommutation and the missing symmetric block on B0. Hence it gives 4(c0+5c1) independent cycles for q=a0 tensor s+b0 tensor u whenever Omega(s,u) is nonzero. Exactness at the next height supplies preimages from the top, all with vanishing symmetric output.

Here is a bound for those preimages without invoking tightness. Choose a nonnull vector n with gamma_n^2=1 and write S=S_+ plus S_- for its two eigenspaces. Both are symplectic two-spaces, since gamma_n is symplectic self-adjoint. Choose s,u spanning S_+ with Omega(s,u) nonzero, and complete a0,b0 by c in A. Write a top preimage as a0 tensor v_a + b0 tensor v_b + c tensor v_c. Its five symmetric coefficients must lie in the spectator kernel K_S+K_R:

    s tensor v_a,  u tensor v_b,  u tensor v_a+s tensor v_b,
    s tensor v_c,  u tensor v_c.

The pure-vector portion of each v_a,v_b,v_c lies in V tensor Q. Indeed, modulo Q, the projection of s tensor v to the 16 is injective in v for every nonzero s (likewise u). A decomposable s tensor v cannot lie in the pure trace submodule: in the trace embedding gamma_i w, evaluate along a nonnull vector perpendicular to v to get gamma_e w=0, hence w=0. Applying this coordinatewise modulo Q proves the claim.

For the scalar and n-parallel coordinates, the trace of s or u identifies their condition with the same F=K intersect (E0+Q), since gamma_n acts by +1 on both. These give at most 3f dimensions. For the perpendicular vector coordinates, V_perp identifies with Hom(S_+,S_-) by Clifford multiplication. Both have dimension four; the nonzero Spin(4)-equivariant map is an isomorphism (the two half-spinors give the vector in their tensor product). Thus each perpendicular coordinate has two independent columns, indexed by s,u, with values in S_- tensor Q. Let C=K intersect Q, purely in E1. The a-column at s and b-column at u lie in S_- tensor C (dimension 2c1 each). The sum of the a-column at u and the b-column at s lies in S_- tensor C, allowing at most 2(dim Q+c1) dimensions for those two columns together. Both c-columns lie in S_- tensor C, allowing 4c1. This bounds all symmetric-zero preimages by

    3f + 10c1 + 2 dim Q.

The count uses only necessary equations and allows all mixing in F. It does not assign an invariant complement to the kernel. The argument on the indexed dual is identical.

## Combine the two signs

The cycle images require at least 4C0+20C1 preimage dimensions in sum. The preceding bound and f+f'<=a+C1 give

    4C0+20C1 <= 3a + 13C1 + 2(b-alpha),
    4C0+7C1 <= 3a+2b-2alpha.

Substitute C0>=a-d_S-alpha and C1>=b-d_S-alpha:

    a+5b <= 11d_S+9alpha <= 11d_S+9d_16.

If b=0 use C1=alpha=0 directly; if a=0 use C0=0 directly, giving the sharper specializations in the result. The intermediate inequality with the actual pure intersections is stronger when these are available. The proof uses the strict free-quotient derivatives on the vertex fibre and no homogeneity, numerical calculation, or inventory data.
