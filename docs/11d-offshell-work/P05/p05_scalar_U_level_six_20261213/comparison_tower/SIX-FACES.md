# Six-type reductions by the first, third and fifth heights

Continue [SIX-SINGLET](SIX-SINGLET.md) under [FREE-DELETION](FREE-DELETION.md).
Of 31 six-type supports at that step, the tests here exclude 25.
This is a test of strict free deletions from N. All proofs are in
characteristic zero. Only actual supports are tested: every named
index has positive count. The cone generators may have zero counts.

## First height

Use the forward and indexed-dual kernels A and D of [SIX-GRID](SIX-GRID.md).
An edge between two isotypes with common source multiplicity p and
invertible transfer imposes nonnegative sum of surpluses. At equality
A at one end and D at the other are exact annihilators under that
transfer: both cross inequalities are saturated. This applies also to
a loop, and to block-diagonal transfers with any nonzero scalar per
spectator. The kernels themselves may mix spectators.

The [neighbour ledger](ten_neighbours.log) checks the indicated
identities on each ray using the original character rows. The
[ladders](ten_ladder.log) use the same moment equations as SIX-GRID.
All cited edges mean strictly positive squared norms; the norms need
not coincide for different spectators. The vector tensor rule is
multiplicity-free for these edges.

* 22,21,19,18: [proof](six-local/path22/DECISION.md),
  [exact affine bounds](six-local/path22/flow.log). The positive
  path and loop are forced independently of both unknowns. In the
  last case x11 is positive on the support, not necessarily on every
  generating ray. The [second check](ten_axis_exact.rs) substitutes
  the affine table in every moment equation with denominators cleared
  by 99. The earlier unscaled diagnostic ten_axis_check truncated
  divisions and is not used.
* 43: the top is t vectors, with only t copies of 3111 one height
  down. Each side needs t. Otherwise one line maps just to S by
  Clifford multiplication (and cannot vanish by unit injection).
  Any row B on the next action out of that S satisfies
  v^t B gamma_i v = 0 for every axis i, by anticommutation. Hence
  B = -gamma_i B^t gamma_i for every i, so B commutes with all even
  gamma products. It is scalar, hence zero. All of S consists of
  cycles for a fixed unit charge q. By its differentiated square
  they are hit from the top; projecting to this copy gives only
  span{gamma_i q}, of dimension at most nine. This is impossible.
* Write Z=3111 and H_j for the hooks 4000,4200,4220,4222.
  For pure Z, S tensor Z consists of the two chains G1 through
  G4 and H1 through H4 with positive consecutive edges, end loops
  and all four cross rungs. At 28,27,21 and 78 the G1-H1 edge
  has negative summed surplus, respectively -x14 and -x78.
  At 28,27,17 all but G1,H1 are connected and tight from a loop,
  so one side must inject a 128 by a unit label into 9+44.
  At 28,27,18 only H2 remains. The SIX-GRID polynomial applied
  to its column has positive G4 entry: distance three, with a
  positive path H2,G2,G3,G4, so only the cube contributes.
* At 28,27,16 the top is s S + t Z. The four tight hooks have
  shared kernels by the H4 loop and propagation. Take a nonzero
  line on either side, say forward. The G3 and G4 capacities sum
  to 2(s+t); the transfer is invertible on the S and Z blocks by
  blade multiplication and the Z ladder. Thus A4 is exactly the
  annihilator of D3 under this transfer. The H3-G3 edge shows
  that the pure Z insertion of our line is in A4: the two transfers
  on the Z copies differ only by nonzero multiplicity scalars.
  Hence only G1,G2,G3 are possible. The torus (3,-1,-1,-1) fixes
  an anisotropic charge (sum of opposite all-equal spin weights).
  Z reaches 12 while these outputs reach 6,8,10. This contradicts
  injection, as in [FIVE-MIXED](FIVE-MIXED.md).
* At 29 the top has only Z and 3311, with total multiplicity p.
  Both have nonzero G3-H3 transfer by [these rows](ten_top_blades.log).
  The two ray substitutions give u(G3)+u(H3)-2p=-x29.
* At 82 the top types are S,Z,T=5111. The H chain receives Z,T;
  the K chain 6000,6200,6220,6222 receives only T. For the lists
  with 51 or 57, H1+H2 has deficit x51 or x57. The consecutive
  transfer is invertible on both contributing types by the ladder
  calculation. With 44 all eight positions are tight. Take a
  nonzero common kernel line on the K chain on one side. The
  K4-H4 edge puts its pure T insertion in the H4 kernel by the
  H4 loop on Z,T. Invertible consecutive transfers propagate that
  pure insertion down to H1: rescaling a pure T line does not
  change it. No channel remains for a unit charge.
* 48,47: [proof](six-local/loop48/DECISION.md) and
  [signed capacities](six-local/loop48/audit.log). The 3111 loop
  is invertible on all four contributing types. Its deficit x32
  cannot be supplied by mixing them.

## Three-coordinate maximum

[Columns](ten_facemap.log) and [list audit](ten_three_more.log).
Use the sum of three doubled coordinates and the Levi SL(3) x Spin(5).
Write A for the three-space, S now for the symplectic four-spinor,
V for the five-vector. As in [THREE-FACE](THREE-FACE.md) the grade
-1 labels are A tensor S and their polarized square is proportional
to (a wedge b) Omega(s,u). Thus any such q with nonzero square
symbol acts injectively from the top and exactly at the next height,
on either side. Roots outside the Levi lower height by at least two.
The column table subtracts the grade -1 labels times each top from
its own next layer; the remainders vanish. Only columns starting
one height lower supply surplus.

* At 45,44,28,27,21 the sole top at 24 is a scalar and no column
  starts at 23. The grade -1 source is irreducible. Each side
  must use it by injection; there is room for only one.
* At 14,13 and 15,14,13 the top at 20 is A tensor B, with B a
  sum of scalars and vectors. Only 8 contributes excess, entirely
  in exterior square A tensor S. The symmetric A block is tight.
  The proof of THREE-FACE applies with its V tensor D replaced by
  the whole missing subspace B' of B: the even transverse Clifford
  algebra gives kernel Sym^2 A tensor S tensor B'. If zero on one
  side it is full on the other. For independent a,b the injected
  image X(a,S)(b tensor B') has dimension 4 dim B', all cycles
  for q=a tensor s+b tensor u with Omega(s,u) nonzero. Its
  preimages must lie in A tensor B' by symmetric multiplication
  on the quotient by B', of dimension only 3 dim B'.
* At 15,14,9 all four lists have entire top at 21 trivial under
  SL(3), consisting of x9 copies of S. On **each** side every top
  line must project nontrivially to A tensor Sym^2 S. Otherwise
  write z_u for the top spinor on that line. Then X(c,s)z_u is
  alternating in s,u. For independent a,b,c and Omega(s,u)
  nonzero this is killed by X(b,u), moving the letter past X(c,s),
  and also by X(a,s), first exchanging s,u. Thus it is hit from
  the top by q above. But q has image in the a,b coordinates
  while this vector is in the c coordinate. It vanishes. By
  density and linearity the whole line has zero first image,
  impossible. Sym^2 S is the ten, whereas 15 and 14 supply only
  V and scalar changes. The capacity is x9, not the required 2x9.

## Five-coordinate maximum for the three 16 lists

Use the [five-face brackets](FIVE-FACE.md), now with A the five-space
and L=exterior square A. [Signed rows](ten_axis_exact.log) check
that the top at 27 is t=x16 copies of A, and at 26 there are t
copies of the 40 (hook) and t+x9 copies of exterior cube A. This
uses the original character, not a choice of multiplicity basis.

The hook kernel has positive multiplicity D on at least one side,
since the two first images annihilate each other. Take its full
kernel multiplicity on that side. The action there must be wedge,
injective on D by unit-label injection (take q=12+34, whose square
symbol is nonzero). Thus it fills 10 dim D dimensions. Every
second word there vanishes: for two pairs of indices and one base
index it is alternating within the first acting pair and the base.
By exchanging charge pairs it is alternating also within the other
pair and the base. Those transpositions generate all permutations,
so exchanging the pairs is even, contrary to anticommutation.

All 10 dim D are q-cycles. Any preimage from the top has zero
hook part. But the hook projection of q tensor v is injective
in v: a completely alternating tensor would force the first four
components to vanish by repeated indices and the fifth by comparing
12|5 with 15|2. Modulo D this projection is followed by an
injection on multiplicities. Thus the preimages have dimension at
most 5 dim D. Contradiction. This leaves **six** lists in the
ledger, not six constructions.
