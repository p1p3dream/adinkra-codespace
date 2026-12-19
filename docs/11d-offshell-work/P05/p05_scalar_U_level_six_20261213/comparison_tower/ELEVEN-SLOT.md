# A second copy of the 4224 is forced by a late scalar

Work with the ungraded, strict, free-deletion assumptions of
[FREE-DELETION](FREE-DELETION.md). Write M for the vertex, J for the
charge augmentation ideal, Z for the scalar subspace, c=dim Z and
f0 for the invariant two-charge word. Multiplicities below are for
Spin(11), not the transverse group.

**Claim.** If m(165)=c or m(330)=c, and f0² vanishes on Z, then

    m(4224) >= 2c.

Neither f0 nor the individual charges have to vanish on Z.

## All scalar vectors have depth at least seven

Take the saturated pair type T (165 or 330). The alternating two-letter
map through T from scalar inputs has a multiplicity matrix B: Z -> M_T.
In the other direction the invariant contraction to scalar outputs has
matrix A: M_T -> Z. By [PAIR-GATE](PAIR-GATE.md) its transpose is
injective, so A is invertible. Their composite AB contracts four
charge letters with the invariant tensor given by pairing the two T
channels. Projection to T on the intermediate vertex inserts no
additional operator: T letters on a scalar already land there.
At the origin the letters anticommute. The space of invariant exterior
four-words is spanned by f0² (primitive degree four and primitive
degree two contain no scalar, [decomposition](ten_primitive.log)).
Thus AB=0, hence B=0.

The exterior cube is spanned by wedges of one letter with T. Indeed,
its primitive constituents 1408 and 3520 have two-slot Casimir
means 100 and 328/3, respectively, strictly between 96 and 112.
Both pair types occur in each, since the scalar contraction vanishes.
The remaining constituent is S. It too is reached: wedging any nonzero
primitive pair in T with a suitable letter gives nonzero symplectic
trace, since this trace is contraction of the pair against the letter.
Each constituent occurs once, so this proves spanning for either T.
As all T pairs kill Z, J³ kills Z. Freeness over a nine-charge
exterior subalgebra now gives Z contained in J^7 M, by the monomial
annihilator argument in [VECTOR615](VECTOR615.md).

## The two independent tests

For a nonzero scalar functional phi killed by f0*, take its greatest
nonvanishing depth k, meaning phi is nonzero on J^k M but kills
J^(k+1) M. Extend by zero on nonscalars. Then k>=7. Its leading form
on the charge head is primitive because f0 commutes with all letters.
The head has at most one copy each of 1408 and 4224. Primitive
exterior powers stop at 16 and the [list](ten_primitive.log) leaves
only k=11 (4224) and k=13 (1408), each of multiplicity one.

For r=5,11 fix the primitive copy of 4224 in the exterior r-letters.
Restriction of the r-letter evaluation of phi gives a vector in
Hom(4224,M*). It has depth at most k-r, and has exactly that depth
when the leading form has nonzero r-slot projection to the chosen
copy: evaluate on the remaining k-r letters applied to a head lift.

    leading k     five-slot depth     eleven-slot depth
        11               6                     0
        13               8                     2

The five-slot projections are [FIVE-SLOT](FIVE-SLOT.md) and
[ONE-SCALAR](ONE-SCALAR.md); the eleven on eleven is the identity.
For the new entry use the same orthonormal exterior masks as those
notes. With A13 and A11 the archived integral highest tensors,

    < A13, A11 wedge e28 wedge e31 > =  -3141600
    < A13, A11 wedge e29 wedge e30 > = -17278800.

[Two traversals](ten_eleven.rs) count 5138 and 7116 contributing
words [respectively](ten_eleven.log). A [separate shuffle](ten_slot_cross.rs)
inserts the pair in reverse order, corrects that sign and sorts by
adjacent swaps. It [checks](ten_slot_cross.log) the totals and rejects
every single contributing sign change and omission. The source degree
13 rows are in ten_slot13.tsv; both degree 11 and degree 5 rows are
in ten_slot.tsv. No new highest-vector search is used.

Add the two evaluations to define a map from Z* plus Z* into the
4224 multiplicity space of M*. This intertwines f0* acting diagonally
on the source. Any nonzero kernel contains a nonzero pair killed by
that nilpotent. But the two nonzero images in such a pair could not
cancel: their greatest depths lie in disjoint sets, and either map
alone is nonzero on every nonzero functional killed by f0*. Thus
the map is injective. This proves the claim without splitting M
into charge degrees.
