# Height 27, y=t: the shared 175 graph identifies the two high-slot kernels

Only the last support (45,44,28,27,19,18) on its previously necessary face y=t is considered. This is a new five-height constraint, not an exclusion or construction. No three-height step is used.

## Notation and result

The two top spectators are T=70 and T'=45. On one side let A and B be the pure T kernels of its exclusive 450 and 35 slots. Let C and D be the pure T' kernels of its exclusive 210 and 15 slots. From the previous five-height receipt, C and D split the T' multiplicity space, pure 175 is injective on both spectators, and the full 175 kernel is the graph of an isomorphism K from T to T'. The reverse graph is L, with K^t L=-I in common dual frames.

**New equations, on both sides:** K(A)=C and A+B is a direct sum equal to the full T multiplicity space (replace K by L for the reverse side). Therefore K(B) and D are both complements to C. The audit does not identify those complements or rule out their tilt.

## Literal joint tests

For a pure T multiplicity line a in A, its shared 175 relation identifies it with the pure T' direction K(a). If K(a) is in D, the minimal relations are T450 missing, T'15 missing, and the coupled 175 graph. If K(a) has both C and D parts, take those two T' lines with respective missing 210 and 15, and couple the T line with their sum on 175. The signs or nonzero scalar factors in the graph are absorbed in the choices of these basis lines; there is no restriction on the unknown graph matrix itself.

Both cases force zero on a guaranteed nonzero first-image target. The first hits are in weight (-1,0,0,2,2); there are respectively 71 and 99 columns, ranks 71 and 94. Thus K(a) must belong to C. If the line also misses 35, its normalized graph now has a single T' partner missing 210. The minimal relations T450 and T35 missing, T'210 missing and the coupled 175 graph again force a guaranteed target to zero, in weight (-1,0,1,1,2), 129 columns and rank 129. Thus A intersects B trivially.

The same statements hold in the indexed-dual coordinates, replacing the five-space by its dual. Tight 450, 35 and 210 imply that reverse kernels are the annihilators of their forward kernels. The two inclusions K(A) contained in C and L(Ann A) contained in Ann C give opposite dimension inequalities and hence equality. The two disjointness statements similarly give A+B equal to the full T multiplicity space.

## Exact implementation and checks

The Casimir on Lambda^2 A tensor each trace-free spectator is built directly on the tensor coordinates. Its rational spectral projection isolates the relevant slots. The 70's 175 and 35 share a Casimir eigenvalue, so the code separates them by their distinct highest weights: (2,1,1,0,-1) cannot occur in cubic symmetric tensors, and (3,0,0,0,0) cannot occur in the 175. Exact lowering gives 175 matching pure weight generators in the two spectators (normalized as a pair), and 35 generators in the exclusive channel. This binds the literal mixed relation rather than treating the shared channel as two absent pure columns. Modular pivot selection of the 175 orbit only supplies a lower bound in the known highest representation dimension. The derivative systems and row certificates are checked by exact integer arithmetic.

The first-image equation is the one in FIVE-FACE: a completely alternating unknown is added to p(v,w)f(u)-p(u,w)f(v) and must vanish on each first relation in its last argument, while f annihilates the literal first relation space. The tested guaranteed targets are: pure T' 175 on each included copy (injective by the earlier proof); the opposite exclusive 210 or 15 on a line missing 15 or 210; and pure T40 when 450 is absent, by the known 450/40 pair obstruction. They are independent on their marked direct sum. certificate.rs verifies explicit integer identities on every column of the relevant literal rows: respectively -28, 28, and 12096 times a guaranteed nonzero target. Additional first relations cannot repair such an identity.

The additional exact unit-label test at e01+e23 did not kill any of the nine minimal graph cases; the exclusion here uses the differentiated first-image identity. A limited follow-up using two 70 lines missing 450 and 35, with their 45 partners in the aligned and tilted complementary arrangements, gave no deficit on the tested guaranteed images. Likewise the smaller isolated tests adding the 45's 10 or 40 relations did not rule out a guaranteed image. These are scoped diagnostics only; the compatible simultaneous coupled system is still unread, including its shared 40 constraints.

All output is from the single five-height calculation; no older support sweep, remote work or physical read was run. Hashes in shared.sha256 bind the exact proof operands and scratch diagnostics.
