# Highest possible slice: a volume image and the null block

Assume [strict free deletion](FREE-DELETION.md), without a price
restriction. This note is conditional on maximum doubled first height
19. It is not an exclusion. Write M for the vertex of C, X and Y
for the two 16-dimensional halves of the charges lowering and raising
by one, S for the Spin(9) spinor 1111 and W_j for height 19-j.
Let T=W_0, L=X T, Z=3111 and B=3333, in doubled transverse
coordinates. Do not confuse the letters X with the generic
multiplicity character, whose total dimension is denoted D below.

## Half-volume and the head

The top is Z, B or Z+B, each constituent once. Indeed the highest
height on a generating lift of the charge head is three, with
precisely these two candidates by [SEVEN-LEVI](SEVEN-LEVI.md).
All words can be ordered with at most sixteen Y. Reaching 19
forces all sixteen and no X. Thus T comes from precisely the
corresponding height-three summands via the volume Omega_Y.

**Half-volume observation (Sol).** On the dual the opposite
16-letter volume is injective on T*. Thus it generates a free
16-letter block, by the socle test: any nonzero kernel in a free
exterior module would meet its socle, the volume on its generators.
One more letter is possible: transpose X(q) for an anisotropic q,
which is exact by the longitudinal derivative of the square. Lift
T* through it from indexed height 18. The 17-letter volume is
injective on the lifts, giving a free block at heights 2 to 19.
Its Weyl reflection is disjoint. This gives D >= 4 dim T.

This is not freeness over the 32 letters. In fact the full volume
kills M. In the [incoming relations](SPIN12-GATE.md) at zero,
prewedge the relation on a quadratic b with the 31 complementary
letters to isolate volume times lambda_i b. These span the cubic
head of the cover. There is no implication from the half-volume
to a full one.

**Extension.** Every forward word X^j T lies in im Omega_Y by
anticommutation. In particular L lies in ker Y. At height 18
the joint map Y to Hom(S,T) is onto by the first 15 Y letters on
the same head lifts. Put W_1=S tensor T + Delta as characters.
Thus Delta is effective and contains L. If the active top uses
all height-three head types, Delta equals L: modulo X T the words
at 18 must be pure Y of length 15 on height-three generators,
since a word with X can have that X applied last. This gives the
reverse dimension inequality.

At unit q the map X(q):T -> L is injective. Its further action
on L has kernel X(q)T, by exactness and height. Therefore
dim X^2 T >= dim L - dim T. Lift T, L and X^2 T simultaneously
through Omega_Y. Their preimages generate a free Y-block by the
same socle test, now supported at heights 1 through 19. Reflection
again doubles the bound. Hence D >= 4 dim L. None of these
arguments identifies word length with a grading of M.

## Incoming constraints on the first image

At maximum height on the quadratic and cubic coefficients the
pure-spinor ring is the polynomial ring on S modulo the invariant
quadratic: the only quadratic relation of that height is the
highest component of the vector relation. Thus the two spaces
are V+G4 and Z+B, with V the nine-vector and Gj its j-forms.
Indeed Sym^2 S=1+V+G4 and Sym^3 S=S+Z+B. Multiply the incoming
relation for a quadratic at height two by Omega_Y. The Y terms
vanish, and the X terms are exactly the adjointly indexed
multiplication from the quadratic to the cubic followed by the
top map. This uses the actual generator images, including any
radical corrections: a height-three generator lost from the head
maps into the charge ideal and is killed by Omega_Y since any
positive-length word would now exceed the 16 raising slots.

V relates only to Z and the coefficient is nonzero: a nonzero
linear polynomial times a nontrace quadratic is not divisible by
the irreducible trace. The G4 coefficient on B is nonzero since
multiplication spans the quotient and S times V misses B. The
G4 coefficient on Z is nonzero too. Otherwise the harmonic cubic Z
inside S times Sym^2 S could use only the vector channel in the
last two slots, since its trace is zero. In real compact coordinates
such a symmetric tensor would have entries sum_i u_ai (g_i)_bc.
Contract symmetry in a,b against g_j in b,c. It gives 16 u_j
equal to a sum of nine orthogonal gamma products on the u_i.
For the maximal norm u_j this is impossible unless all vanish.

Thus on Z the V channel is absent, and with a single top type G4
is absent. With both there is one linked G4 relation. These are
statements about the actual forward first map on T, not all the
available slots.

## First-channel costs

Compress the longitudinal square return to either constituent.
The [SIX-GRID](SIX-GRID.md) cubic must have dependent columns
on each used set. Apply [the Z graph](ten_ladder.log) and the
[B graph](HIGH13.md). The [reader](ten_volume19.rs) and [second
prime](ten_v19price.rs) enumerate just the 8-bit and 5-bit supports.
Full rank modulo either good prime excludes a set in characteristic
zero, not conversely. Each superset of a dependent mask can be
charged at the cost of the mask. Z uses the order G1..G4,H1..H4;
B uses 2222,4222,4422,4442,4444. On mixtures charge only the
union, allowing even a shared copy and relaxing the linked relation.
Use [TOP-FOUR](TOP-FOUR.md): all Spin(8) tails at first coordinates
11 and 10 of the generic character pay respectively for T and
Delta. Interlacing and D5 dimensions give these bounds from the
two layers alone ([first](ten_volume19.log), [second](ten_v19price.log)):

    T       dim L at least     D from n=11     D from n=11,10
    Z             128              299904           486267
    B            6468             1365728          8602034
    Z+B          3902             1665632          6005540

Other layers, the inventory bounds and further relations may
increase these prices. These are not feasible examples.

## Why a 256 here is not a physical decision

The cheapest Z mask is 20: G3+H1, the 84 and 44. Any other Z-only
mask costs at least 299904+241353 from the two layers. For mask
20, X(q):T -> L is onto at every anisotropic q. The square at
zero kills the entire L for every such q, hence for all q by
linearity. Thus X^2 T=0. On the active longitudinal ray of
[LONGITUDINAL44](LONGITUDINAL44.md), X acts on T exactly by its
constant term and on L only by its linear term into T. Both are
killed by the opposite charges there, by height and Y L=0.
Over the Laurent field T+L is a 256-dimensional active Clifford
simple. It is a submodule on the ray, not a projector at the origin.

In the ordinary cover the filled theta form with cubic coefficient
at height three maps after Omega_Y into the count j=0 sector of
[GD-WAVE](GD-WAVE.md): all radical theta letters have been removed
and all lambda letters are active. The quotient map carries those
top values to the indicated T, since positive-order corrections
would land above 19. The active charges preserve j. This sector
has **no** ordinary wave kernel modulo incoming gauge. Indeed on
the null line the differential preserves total radical count;
on count zero only the active Clifford differential d on the
active lambda polynomial ring remains, modulo its one trace q.
Before reducing by q, d^2 is a nonzero unit times q after inverting
the ray parameter. Lift a cycle, write d v=q w, apply d again
and cancel q in the polynomial module. Then v is a boundary,
including at the cubic term with w quadratic.

This exhibits non-wave preimages, not a proof of wave annihilation.
An ungraded quotient could identify images from different counts.
The ghost differential is not an endomorphism of C. The actual
test remains [MIXED](MIXED.md); the 256-dimensional block cannot
be identified with the physical wave just by its dimension.
