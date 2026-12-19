Source digest: 979c9cb4efe26cda2a873fe28060b790b60056e9d171396ab15f1a7f544134ce

Original independent review, omitting routing headers and private work paths.

# Hand audit of INVISIBLE117.md (regular gauge equations versus strict irreducibility)

## Receipt

- File audited: docs/11d-offshell-work/P05/p05_scalar_U_level_six_20261213/comparison_tower/INVISIBLE117.md
- sha256 e1776768d4feb125896519ece3966bb4f9cbbe5a821ae6ef5c99173d913e63b5, recomputed locally and matching. The file has 225 lines, and all of them were read.
- Scope: a hand audit of INVISIBLE117 only. Cited files (TRANSVERSE-JET, the ordinary 583 README, the 117 inventory note, the 329273 basechange README, ten_invisible117.rs and its log) were taken as given and not re-audited.
- No repo edits and no jobs. The only computation was an inline Weyl-dimension evaluation, a few seconds of exact rational arithmetic, run from scratch without repo code.

## Verdict

PASS. The visibility lemma, the parity argument and the 117 bound are correct as written. I found no error. There is one hypothesis to make explicit in the 117 section (item 4) and a few citation and scope points. None of them changes a number.

## 1. Visibility lemma (lines 38-74)

- The setup is correct. P0 = M/mM, a minimal cover P = T x P0 with kernel G inside mP, and equivariant choices over the completion by reductivity.
- K = the intersection over l in Hom_T(M,T) of ker(l mod m). It is Spin-stable because Hom_T(M,T) carries the induced action. It is realized by finitely many rows since P0 is finite-dimensional.
- Unit minor: the rows separate the complement A modulo m, so B restricted to T x A has a dim A x dim A minor that is nonzero mod m, hence a unit of T. Restricting to those rows gives an isomorphism on T x A. So every element of ker B is a graph over its K coordinate, and G, which lies in ker B because the rows factor through M, injects into T x K. This checks.
- Specialization: the minor stays a unit after any substitution through the origin, so injectivity of the image of G holds on any line through 0. Because the argument uses images, it needs no base-change statement about G. Projection along the Spin-stable splitting K + A is Spin(10)-equivariant on the line. This checks.
- Linear parts: for g in G inside mP, the linear part of B(g) is B0(g1) = 0, so g1 lies in (m/m^2) x ker B0 = momentum x K. This checks.
- Right exactness gives P0 = (specialized fields) / (image of specialized gauges) for any presentation. Regular gauge-invariant free-valued equation rows are elements of Hom_T(M,T), so their kernel at zero contains K. This checks, and the note correctly separates this from specializing a solution sheaf.

## 2. Top two slices (lines 76-147)

- U restricted to Spin(10) is Lambda of a half-spinor. Its top is one line at 8 (doubled), and height 7 is 8 + 8 (remove a positive mode or add a negative one). This checks.
- One parity of X implies nothing at n - 1, since weights within an irreducible differ by roots, which are even in doubled coordinates. This checks.
- If K is empty at heights m - 1 and above, the image of G vanishes at those heights on the line (torus-equivariant injection into K), so P0 there carries the generic characters. That gives P0 stopping at m and dim U1 = 16 dim T0. This checks.
- The bracket defects of the lifted charges lie in G, inside mP, with linear parts in momentum x K. Projected to heights m and m - 1, where K is empty, the first-order identities are literal. This is a clean use of the second graph-lemma bullet.
- RL = 0 because Y0 kills T0 and the zero-order brackets are exterior.
- The dimension squeeze holds: dim im R <= dim U1 - rank L = 16 dim T0 - rank L = dim A0, so g_i A0 = im R for all nine i. Then g_i g_j stabilizes A0, and the even Clifford algebra of nine dimensions is Cl(8) = End(16), giving A0 = S x B0. This checks.
- X0(s) is injective on T0. The longitudinal derivative of X(s)^2 gives X0'(s) X0(s) t = t on the top projection, because X0'(s) t sits at height m + 1 and is zero there. So B0 = 0, A0 = 0 and R = 0. The derivative of Y(s)^2 then forces Y0(s) from U1 to T0 to be nonzero, a contradiction. This checks.
- **Weyl minima, recomputed independently** (minimum over the five simplex vertices):
  - doubled first 7, spinorial: 7040
  - doubled first 8, integral: 935
  - doubled first 9: 22880
  - doubled first 10: 2717
  - doubled first 11: 64064
  - So the least dimension at height >= 7 is 935, from (8,0,0,0,0), with the spinorial branch at 7 larger (7040). The concavity argument holds: the log of the Weyl dimension is a sum of logs of positive affine functions on the dominant simplex, so it is minimized at a vertex, and each factor has nonnegative slope in a.
- The ordinary 583 = 66 + 165 + 352 has maximum doubled height 4 (the metric), below 7, so conclusion 1 applies.
- **Cite:** the bracket constants (same-half equals null coordinates times spinor metrics; mixed equals Clifford multiplication) come from TRANSVERSE-JET, which I did not re-audit.

## 3. Polynomial subfamilies (lines 149-177)

- This matches my earlier independent check. z (central -1) and W (the 32-fold product) each anticommute with every charge, so zW commutes with H and with Spin(11), and W^2 = c (p^2)^16. On the generic fiber both factors act on U as chirality up to sign, so zW reads the central sign on X (+1 on integral, -1 on spinorial).
- With both parities compulsory, the two saturated kernels have strictly intermediate rank and torsion-free quotients. This is exactly the note's definition of reducible.
- The disclaimer is right: the projector is not integral, and it makes no vector-bundle, homotopy-simplicity or dynamics claim.

## 4. The 117 bound (lines 179-208)

- D5 (3,3,1,1,+1) and (3,3,1,1,-1) (doubled) have dimension 560 each. Their first-coordinate extremes are D4 (3,1,1,+1) and (3,1,1,-1), 56 each. This checks.
- Z = 3111 restricts to Spin(8) as 56 + 56' + 8 + 8', and S as 8 + 8'. So Res(Z - S) = 56 + 56' at height 11. At height 10, S x (Z - S) has coefficient -1 at the scalar, since S x S contains the trivial once and S x Z does not. Restriction from B4 to D4 is injective on characters by equal rank. This checks.
- A vertex height space is an actual Spin(9) module. If K were empty at height 11 (or 10), that slice would equal a virtual character with a negative coefficient, which is impossible. So K has weights at both heights. Weights of one irrep share parity, so two irreps are needed, with minima 64064 (spinorial, first >= 11) and 2717 (integral, first >= 10). Total 66781. This checks.
- **Make explicit.** The height-10 character S x (Z - S) assumes the generic 117 inventory has nothing at doubled first coordinate 2 (X_{n-1} = 0) and that n = 3. Otherwise U_8 x X_2 adds to height 10 and could cancel the -1 at the scalar. The parity of the paired 560s suggests X_2 = 0, but the note should state it and cite the inventory keys (the generic inventory list includes other keys besides 117).

## 5. What is and is not decided

Decided, under the note's definitions:
- Any finite Spin(11)-covariant strict module of nonzero generic rank whose regular-equation zero-momentum cohomology has dimension below 935 (including the ordinary 583) has both Spin(10) parities in X. It is therefore reducible in the saturated-subfamily sense, by the polynomial kernels of zW plus or minus sqrt(c) (p^2)^8.
- Consequence for the target: irreducibility in this saturated sense is unattainable for any model with an ordinary regular vertex. A meaningful target must require integral (split) invariant complements, or quotient by these J-saturations. GLOBAL731 (strict, momentum-free, MIXED) is the relevant notion at that level.
- The 117 inventory forces at least 66781 zero-momentum classes invisible to every regular gauge-invariant row. So it cannot realize the ordinary 583 at zero under any regular presentation.

Not decided:
- Integral or free-deletion irreducibility of the 11D off-shell module. GLOBAL731 supplies a candidate strict MIXED deletion; my separate audit of it was a PASS, given its cited notes.
- Anything about reflexive, nonfree equation targets tested by tensoring at zero, or the intrinsic kernel of E/mE -> S/mS.
- Dynamics, actions, interacting theory, or simplicity in a homotopy category.
- The actual measured dimension of K for any selected raw presentation. 66781 is a lower bound only.
