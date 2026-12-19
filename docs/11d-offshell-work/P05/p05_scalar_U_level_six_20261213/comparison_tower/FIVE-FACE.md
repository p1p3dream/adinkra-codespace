# The two remaining supports have the same forced split at height 27

Continue [THREE-FACE](THREE-FACE.md). This is a necessary vertex
condition for the same free quotient. It does not rule out either
list. All tensor products and eliminations in the argument are over
characteristic zero.

## The four slots

Now add **all five** doubled weights. At the maximum 27 the Levi
SL(5) has type T of partition (3,1,1,1,0) with multiplicity space E
of dimension t (the common multiplicity of 45 and 44). In terms of
the five-space A this is Sym^2 A times A* modulo the trace copy
of A. Its dimension is 70. Grade -1 charges have label L = exterior^2 A.
On these charges the square polarized into grade -2 is exterior
multiplication L x L -> exterior^4 A, up to a nonzero scalar. Indeed
this is the five-mode spin frame, pairing two degree-two spinors by
one creation and extraction of the volume coefficient. Opposite
grade-one labels pair them perfectly via the parity axis.

In P=L tensor T the four multiplicity-one slots are

    i         partition         dimension       surplus at height 26
    1         42110                450            0
    2         41111                 35            0
    3         32210                175            0
    4         32111                 40            z

Here z is the multiplicity of 28. [Reader](ten_fifth_face.rs) checks
the two highest layers from the whole B5 character: off-Levi roots
drop by at least two. Use vertical two-strips for P. [Log](ten_fifth_face.log)
also shows which slots can reach a vertical four-strip. Determinant
twists are suppressed for the Levi. Neither last label 8 nor 18
affects these layers.

Write A_i in E for the multiplicity kernel of the joint lowering
map X on slot i, and B_i in E* for that of transposed raising.
The parity-axis derivative of the mixed bracket and the zero
product at the vertex give B_i = Ann(A_i) for i=1,2,3, exactly
as for the transverse identity in THREE-FACE. On the indexed dual
replace A by the dual five-space throughout.

## Two necessary linear systems

Fix a top multiplicity line (or a plane for the sharing test). Let
R be its first-letter relations, including traces, and U the resulting
first image. Choose a derivative of momentum giving the coefficient
of axes 0123 in p(u,v)=u wedge v. Use p for this scalar pairing.
Let F(v) be that derivative on X(v), raising height by one, with
F(v)X(v)+X(v)F(v)=p(v,v)I. In particular F(v) kills the top.

* For every top functional l, the array l F(u) X(w) on the top
  equals p(u,w) l plus an alternating array in u,w. It must vanish
  on R in the last letter and top argument.
* For every first-image functional g, extend it to the whole next
  layer. The alternating operator D(u,v)=X(u)F(v)+F(u)X(v)-p(u,v)I
  satisfies

      g D(u,v) X(v) = p(v,v) g X(u) - p(u,v) g X(v).

  Thus g D(u,v) X(w) is p(v,w) g X(u) - p(u,w) g X(v)
  plus a completely alternating array in u,v,w. Indeed the difference
  is alternating in u,v and vanishes for w=v. It too kills R in
  the w and top arguments. An overall negative on the inhomogeneous
  part does not affect solvability.

No stability of U under F is assumed. The coefficient columns for
the alternating arrays precede the functional columns. After including
the rows defining the functionals (traces, or all of R), any extra
pivot on those last columns disproves the necessary condition.
The [integer computation](ten_face_exact.rs) uses highest tensors,
checks all simple raises modulo traces, lowers to the full dimensions
above and eliminates with gcd normalization and checked i128 products.
The two gains in [the log](ten_face_exact.log) are

    absent slots    top   first
       1,3           70     75
       2,3            0    175
       1,4           55    191
       3,4           24    190

Rows here refer to **exact** absence patterns. Additional absence
preserves a top obstruction, since it adds constraints on the same
functionals. For 2,3 an additional missing 1 or 4 already fails
a top obstruction. Thus all four pairs are impossible, on either side.

## The split and the possible sharing

A_1 and A_3 intersect trivially, as do A_2 and A_3. The dual
conditions give E=A_1+A_3=A_2+A_3. These are two decompositions,
not an identification of the two complements. In particular
[replacing a first-line slot 2 kernel by a diagonal one](ten_face_tilt.rs)
gives [no obstruction](ten_face_tilt.log) in these two tests.

In fact A_4=0. Otherwise a missing line has the form a+b, with a
in A_1 and b in A_3 both nonzero by the pair tests. Restrict to
their plane. Impose only that slot 1 vanishes on a, slot 3 on b
and slot 4 on a+b. Even allowing all of slot 2 to survive,
[the two-copy system](ten_face_free2.rs) has
[360 extra pivots](ten_face_free2.log) on first-image functionals.
Any omitted relations are **only** on slot 2: on this plane the
kernels for 1 and 3 are the indicated complementary lines and the
kernel for 4 is exactly the indicated diagonal. Killing even both
copies of slot 2 removes at most 2*35=70 functional dimensions,
nowhere near 360, and only adds constraints on the alternating arrays.
Thus the contradiction survives all tilts. Separately [including](ten_face_shared.rs)
a slot 2 relation on a gives the [same 360](ten_face_shared.log).
Dropping the diagonal relation gives zero gains in both controls.

The dual argument forces B_4=0 too. Thus slot 4 must accommodate
two disjoint rank demands of t each, i.e. z >= t. The new information
is the simultaneous kernel structure, not a new size bound. No equality
of A_1 and A_2, no actual module and no strict global decision follows.
