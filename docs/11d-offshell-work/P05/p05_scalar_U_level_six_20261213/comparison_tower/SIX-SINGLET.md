# Two exterior grades of a scalar top

Use the characteristic-zero [strict free deletion](FREE-DELETION.md)
hypotheses. This is a necessary condition on the free discarded
quotient, not its existence or irreducibility of the field theory.

At maximum first height m suppose there are only d transverse
singlets. Write u_i for the multiplicities one height down of
V_i = gamma-traceless i-form spinors, V_0=S, V_1=Z, V_2=W,
V_3=Q. Write g_j for exterior grades G_j of the nine-vector two
heights down, and h_j for the hooks of [TOP-FOUR](TOP-FOUR.md).
Then, without a smallness condition on d,

    g2 + g3 >= 2d + 2(u0 + u1 + u2).

## Why each side costs both grades

Let X(v) lower at the vertex, F(v) the returning height component
of its first derivative along the momentum coordinate dual to its
square. Normalize to {X(v),F(v)} = (v,v)I. Project the identity
to the relevant heights and use a transverse-equivariant frame.
Take a unit real q in the compact spinor form, complexifying as
needed. The top map S tensor D -> W1, w tensor z -> X(w)z, is
injective: on top F(q)X(w)z=(q,w)z by Schur and the square.
Here D denotes the top multiplicity and W1 the first layer.

Consequently

    F(q) X(q) X(w)z = X(w)z - (q,w) X(q)z.

Project back to the spinor of a fixed nonzero z by a multiplicity
functional taking z to one. The two-letter input is alternating,
hence only G2 and G3. Each occurs once in S tensor S. Thus on
the left each grade contributes a scalar multiple of the Gram
operator on w with rows q^t gamma_I w, for blades I of that grade.
Indeed the unique return intertwiner is the adjoint contraction up
to scale, even if there are many output copies. A missing grade on
this z would give zero coefficient there. For the first coordinate
unit q the noninitial diagonal entries give both equations

    a + 7b = 1,   4a + 4b = 1.

[Literal blades](ten_sum23.rs) give determinant -24, in agreement
with [the earlier axes](../minimal_tower/edge641/channels.log).
Hence a=b=1/8 and neither grade can be missing on any line. Each
multiplicity map has rank d. Identically for the indexed transpose
of raising, using its own square coordinate. This avoids any
exterior-cube or length assumption in the scalar argument.

## Counting the rest without double counting

Use L,R for these first images in W1 and its dual. They annihilate
one another. The perfectly paired quotients Ann(R)/L and Ann(L)/R
retain u0-2d spinors and all other types. Apply the respective
lowerings from Ann(R), Ann(L) modulo their own pure two-letter
images. On the indicated spare multiplicities there are
p=u0-2d+u1+u2 input copies each in G2 and G3. Restrict to these
inputs, not assuming other types absent. Each input has multiplicity
one per V_i by the minuscule rule. The gamma transfer between the
two grades is diagonal and invertible on multiplicities: blade
multiplication for S; squared norms 276480 and 115200 in units
1/1920 for Z,W by [the Casimir rows](ten_top_blades.log).

If a_j,b_j are the two compressed ranks on those inputs, the
forward grade-2 kernel pairs to zero with the dual grade-3 kernel.
Indeed lift each to a literal kernel by subtracting a preimage
from S tensor L or S tensor R of the same type. In the mixed
transverse derivative ordered YX each term now vanishes on one
literal kernel. In XY, Y kills Ann(R) and X from top lands in L
annihilated by Ann(L). The gamma term descends to the perfect
pairing. Therefore a2+b3 >= p and likewise a3+b2 >= p.

For additivity use [SPIN-SWAP](SPIN-SWAP.md): the complete images
L2,R2 from the two annihilators are orthogonal, and the mixed
composite factors through Ann(R2)/L2. On S tensor S tensor D
this composite is minus the swap of the two spinors times identity
on D, via the first injections and dual surjection. Each grade
therefore needs another d copies. Summing the two grades gives
4d pure + 2d mixed + 2p as claimed.

Two further rows used here follow by the same kernel argument:

* For spare types S,Z only, h2+h3 >= 2u1. No pure or mixed hook
  is needed. The hook transfer on Z has norm 3041280/1920 by
  [FIVE-MIXED](ten_hook_control.log).
* The G4 loop gives g4 >= u0+u1+u2+u3-d: count the mixed d
  and the spare loop, no pure G4. On S this is volume-dual
  blade multiplication, on Z,W the positive diagonal norms are
  774144/1920 and 435456/1920. On Q the G3 to G4 norm is 63 and
  the loop norm 504/5 by [FORM-TOPS](FORM-TOPS.md).

## Applying to the six-type inventory

[Signed rows](ten_sum23.log) are capacity minus required, in listed
order. All entries are nonpositive and some strictly negative for
each of ten 42 lists and two 104 lists. At 42,28,27,21,18,17 add
the hook row; at 42,30,29,28,27,20 use the G4 loop. The separate
[104 certificate](six-local/test104/DECISION.md) uses a weaker
bound and is not another cut.

Both 77,45,44,28,27 lists are also removed by the
[first-jet calculation](six-local/jet77/REVIEW.md) and
[degree-12 argument](six-local/end77/DECISION.md). To clarify
the implication: on T2 the derivative followed after the actual
two-letter action is the displayed composite, so its kernel contains
the actual kernel. Equality of both ranks t after the spare bound
forces equality of the kernels (r there is r* in the jet note).
The ideal test uses all nine G1 weight vectors wedged with every
compatible eleven-letter mask. The ten blocks are all dominant
weights, independently counted by four complementary holes. A
last dual descendant at height at least 4 violates the
[head bound](TEN-GATE.md).

[Second accounting](ten_sum_check.rs) uses the separate layer export,
not the cone arithmetic, and checks signed coefficients and the
[dominant inventory](ten_sum_check.log). Of 45 pending after SIX-GRID,
14 are removed here; 31 remain unclassified by this step.

The exploratory partial-row eliminations ten_johnson, ten_jmod
and ten_omit are invalid: rescaling a row only from a pivot on
can corrupt earlier unpivoted entries. They are not proof inputs.
The normalized-pivot diagnostics ten_project and ten_channels
do not imply that all first-letter channels are mandatory.
