# A strict mixed reduction with all charges, but without Lorentz symmetry

**Counterexample to charge-only rigidity.** There is a simultaneous
polynomial mixed cut of the ambient linear pair removing
2816 regular units from each side, leaving **2330 · 2^32 =
10007273799680** generic components on each side after gauge. It
preserves the ordinary equations modulo unit blocks, all 32 strict
charge brackets, and both vertex and null cohomologies. It does
**not** admit even a reassigned connected Lorentz action on the
new field module compatible with the standard spinor of charges.
This is neither a Lorentz-covariant 11D solution nor an irreducibility
claim for the smaller pair.

Use the two parents and conventions of [OPPOSITE](OPPOSITE.md). The
coefficient ring Γ has the eleven vector quadrics only. No physical
momentum is fixed by choosing a spinor. Work over complex coefficients
first. Generic counts and the cohomology identification use the
archived comparison and resolution hypotheses.

## A single pure line

Take x nonzero with beta(x,x)=0. Evaluating the homogeneous lambda
coefficients at x turns every D into

    d_x = contraction_x - exterior multiplication by B(p)(x,-).

The square vanishes. Choose a constant linear form a with a(x)=1.
Multiplication by a(theta) anticommutes with the wedge term and has
anticommutator 1 with the contraction. This holds over the entire
momentum polynomial ring. In particular ker d_x = im d_x. In the
decomposition of the theta algebra into forms without and with a,
d_x on a times a form without a has that very form as its component
without a. Thus im d_x is a graph, and C_x = coker d_x is free on
the a-containing half, rank 2^31. The signs on the suspended terms
are those at the field slot. The charges descend by anticommutation;
the contracting homotopy is **not** asserted to intertwine them.

Evaluation gives a strict map N -> C_x. An equation solution goes
to zero: d_x of its value vanishes and every closed value is exact.
This works after any specialization, not only at the generic null
prime. Thus C_x is a **discarded** quotient, not a smaller quotient
carrying the waves. There is no conflict with [RAY-QUOTIENT](RAY-QUOTIENT.md).

## Saturating the interpolation count

Use the ordered [5632 rows](pure-lines.tsv) x_i. Cubic evaluation
Γ₃ -> k^5632 is an isomorphism. Each row satisfies all eleven
quadrics over the integers in the five-mode frame. The raw cubic
evaluation matrix has rank 5632 modulo both 65521 and 65537.
Over characteristic zero the first lower bound already suffices,
and the upper bound is dim Γ₃ = 5984 - 352 = 5632. The signed
[generator](point_cut.rs) starts with the basis lines, then compatible
supports, then elementary spin transformations. It reached full
rank before the fallback. The [independent reader](point_audit.rs)
uses the real Clifford axes and descending colex order, not the
producer's sparse pivot rule. [Generation](point_cut.log) and
[check](point_audit.log) are separate. Only the cubic data are
interpolated, not the quartics.

Therefore q:N -> C = direct sum C_x is onto: interpolate arbitrary
theta-valued representatives on the free field cover, then descend
to the indicated quotients. This is the largest number of distinct
line summands attainable by simultaneous evaluation surjection:
modulo momentum and the positive charge ideal each C_x has a
one-dimensional top and N has top Γ₃. This does not optimize over
other constructions.

The lift in [MIXED](MIXED.md) is explicit here. A functional on C_x
gives a functional on im d_x by d_x v -> phi([v]). Extend it to
the theta target using the graph splitting, and precompose with
quartic evaluation. Its class modulo D_4 transpose is independent
of the extension: a difference kills im d_x = ker d_x, hence
factors through the next d_x by the split exactness. The signed
dual action uses opposite momentum as in OPPOSITE. Equivariance
for charges follows either by this construction on the quotient
or by uniqueness under e. The restriction to ker q on the field
side and quotient by the lifted C^* on the opposite side remove
the evaluation unit as a T-block. There is no strict charge splitting
of that unit assumed. The two remaining modules have the ordinary
positive momentum Tor, vertex fibre dimension 10007273799768 and
auxiliary dimension 10007273799185 each. The inherited pairing is
between different modules. The 583 ordinary origin and 256
nonzero-null classes survive. The selected 329273 matched defect
is a separate calculation.

## Reality and covariance are different tests

With real creation and contraction matrices C_i,A_i and parity P
take spatial gamma matrices C_i+A_i, i(C_i-A_i), and time iP.
The antilinear map J is complex conjugation followed by the ordered
product of the five C_i+A_i in increasing order. It squares to one,
commutes with these real-form Clifford generators, and sends mask
m to the complementary mask with sign (-1)^popcount(m & 10), using
zero-based bit positions. The real-coefficient skew spin form has
opposite sign under J, so multiply it by i for a real bilinear on
the fixed space; a common nonzero phase does not change purity.
Use the real-form vector bilinear consistently in the charge and
differential formulas. The table pairs each x with Jx. Interchanging
the summands with conjugation makes the cut real. A change of complex
Clifford basis transports the construction; it does not make it
Lorentz-invariant.

Here is a test on the **retained field module itself**. At zero
momentum use contraction by any nonzero complex spinor z. The
homology of C_x(0) is zero unless z is proportional to x, since
this is the exterior regular module modulo the generator x; on
that line the entire 2^31 survives. On N0 the total homology is
at most 110: the four exterior-free terms of its resolution are
acyclic for this charge, and at the three positive indices the
resolution after reduction has homology dimensions 98,11,1.
Indeed for the first differential the image homology has dimension
1 by the kernel sequence; for each successive image it is bounded
by the previous bound plus the intervening resolution homology,
by the two kernel and image sequences. Finally take the cokernel.
Term suspensions do not change these dimensions.

Since C is momentum-free the kernel sequence is exact on fibres.
Consequently H_z((ker q)_0) has dimension at most 110 off the
chosen lines and at least 2^31 - 110 on them. Thus the high
homology locus recovers precisely this finite set of lines.
Any connected group compatible with the charges must fix every
one of them. Already the 32 coordinate lines force a diagonal
action on spinors. The table also contains lines joining adjacent
vertices of the five-bit cube by signed two-term sums. Hence all
diagonal entries must agree, by connectedness of that graph.
Only projectively trivial connected actions remain. In particular
a new assignment of Lorentz transformations cannot save this cut.
This also excludes all nonempty finite independent point deletions
for the full connected Spin group, since it fixes no spinor line.

For an explicit same-orbit witness, take the vacuum v (the mask zero
line, present) and v + 2 C_0 v (absent since nonzero integer entries all have modulus one,
so no coordinate ratio on a listed line equals two). The second lies on the same Cartan orbit by the unipotent
spin transformation exp(2 C_0 P) = 1 + 2 C_0 P. Its parameter can
vary freely. The bound 110 holds at every nonzero z, not just
at either orbit of the eleven quadrics. No transitivity on their
union is required. An action of the real Lorentz Lie algebra would
also intertwine the complexified algebra, so the same test applies.
The [graph check](point_graph.log) independently verifies all 32
coordinate vertices and all 80 cube edges. Finally C is not
H-projective: every C_x is a direct summand and its vertex dimension
is half that of a free exterior generator.
