# Cubic hook source channel: every nonzero momentum

The earlier generic-rank statement can be strengthened: the abstract cubic
map from the trace-free Young[4,1] hook to two-forms has rank55 at EVERY
nonzero momentum, including null momentum. This is not a global polynomial
right inverse and does not establish a supersymmetry join.

## Analytic proof

Work first over C with the nondegenerate11-dimensional vector metric. For
nonzero null a and u perpendicular to a, let

    H(a,u)_(a1...a4);b = 4 a_a1 a_a2 a_a3 a_a4 u_b
      - sum_s u_as product_(t!=s) a_at a_b.

This tensor obeys the hook Young and trace equations. The cubic contraction is

    Fp(H(a,u)) = 5 (a.p)^3 a wedge u.

The punctured null cone is irreducible. Its incidence space with a.u=0 is a
rank10 vector bundle, hence also irreducible. For fixed p!=0, the condition
a.p!=0 is nonempty and open: the null cone spans the vector representation.
It is therefore dense. The span of all a wedge u on this incidence space is
a nonzero Spin11-invariant subspace of the irreducible adjoint representation
Lambda2(V), so it is all55 dimensions. Restricting to the dense open leaves
this span unchanged, as any linear functional annihilating the open image
annihilates its closure. Each factor5(a.p)^3 is nonzero there. Thus image(Fp)
is all Lambda2(V). For real p, complexification preserves matrix rank, giving
the same statement for the real map.

## Explicit integer null-fiber witness

The frozen null gate uses p=(1,1,0,...), metric diag(-1,+1,...), and55 explicitly
specified integer hooks whose images are10 times the55 elementary two-forms.
The resulting matrix is exactly10I55. Device tests verify35,577,630 tensor
symmetry/Young/trace entries and3,025 full contraction entries. All3,025
changed-output controls are detected. Memcheck, synccheck, normal and replay
pass with identical outputs. See the separate frozen contract and receipts.

## Source dual and scope

The validated embedding j:H31000 -> U12 gives a surjective dual j*:U12* -> H*.
Use the invariant exterior/symplectic pairing and hook tensor pairing when
identifying dual representations with original ones. An unqualified raw
coordinate transpose does not implement those identifications. Composition
with Fp is an abstract local cubic extraction, surjective on each nonzero
momentum fiber. Its full component matrix and relative45/10 anchor
normalization remain unexported.

At p=0 the cubic map vanishes. It therefore has no global polynomial right
inverse onto a nonzero free two-form module. Fiber surjectivity away from
zero means the corresponding sheaf map is surjective on punctured momentum
space, with its cokernel supported at the origin; this does not remove the
origin obstruction or prove gauge compatibility and supersymmetry closure.
No off-shell completion or irreducibility theorem follows from this gate.
