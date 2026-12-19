# No height-12 top, at any multiplicity

In the characteristic-zero [strict free quotient](FREE-DELETION.md)
problem, the largest doubled first coordinate n of the massive
multiplicity space X satisfies **n >= 5**. The new step excludes
n=4, i.e. vertex height m=12. [RIDGE](RIDGE.md) excludes n<4 and
reduces m=12 to transverse form tops W0 involving G4. This proof
allows arbitrary multiplicities and sharing among G0,...,G4.
It needs no search through the lower layers. It does not decide
irreducibility for higher tops or nonfree deletions.

## Two weights suffice

Write S for the transverse 16, G_j for exterior j of the nine-vector,
V_i for gamma-traceless spinor i-forms. At the vertex use

    L  = X(S) W0                 inside W1,
    L2 = X(S) L                  inside W2.

Here X(s) denotes a lowering charge, not the massive character.
L2 is the image of Alt^2 S times W0 by strict anticommutation.
These are images, not whole layers. For q=vacuum plus full mask,
the invariant spin pairing has (q,q) nonzero. On L the kernel of
X(q) is hit from W0, by the differentiated square with its
height-raising homotopy. Its image is in L2 by definition. No
other W2 summands can supply that image.

For a vector of weight w in L, its two possible outputs have
weights w plus or minus (1,1,1,1). Its two possible predecessors
have the same weights. In both tests below neither predecessor
exists: no weight of a form top has an entry of absolute value 4.

1. At w=(3,3,-3,-3) both outputs have dominant representative
   4422. L2 has no such weight by the first test below. Thus no
   V4 occurs in L, since V4 contains w.
2. Now omit V4. At w=(3,1,-1,-3) the outputs are both in the orbit
   of 4220. The second test gives zero there. V2 contains w as
   an extremal weight, and V3 contains w (its multiplicity is
   3-1=2 by S times G3 minus S times G2). Hence L has neither.

Only V0,V1 remain. Each G4 line needs at least three channels by
the distance-2 and distance-4 Johnson rows of [FREE-9592](FREE-9592.md).
Equivalently use the explicit CAR hit there. This is impossible.
No partial-transpose round-trip sign, splitting across species,
or assumption of zero surplus is needed.

## Universal two-letter equations

Let A_j denote the actual multiplicity of G_j in W0. The joint
head pullback embeds its dual into the sum, over v=3111,3333, of

    H_j(v) = highest vectors of weight v in Alt^9 S tensor G_j.

This is [SEVEN-LEVI](SEVEN-LEVI.md): only length 12-3 can read
the top, and the two head types each occur at most once. Use
the FULL H_j(v), independently, not bounds from any return
iteration. For a pulled-back coefficient f write the raised-slot
relation at each ten-mask h as

    R_h(f) = sum_s s^dual tensor [gamma_+ s wedge f]_h.

Here sum over a spin basis; the second factor is a form. The
off-Levi raise cannot receive the all-positive contribution at
this head coefficient (source coordinate -5 is absent). Thus
the actual vector of relations, across top copies, is in the
kernel of the first X map. This applies separately at each head.
The entire transverse group orbit of the relations is killed.
Equivalently form the universal top B(v)=sum G_j times H_j(v)^*;
its tautological relation vectors map to those actual relations
under evaluation on the top pullback.

Every functional on L2 pulls back injectively to alternating
forms on two labels with coefficients in W0 dual. Push these
coefficients into the two head spaces above. In either component
every contraction in the first label must annihilate the relation
vectors and their translates in the remaining label and top.
In test 2 it must also annihilate V4 there, since V4 is already
absent in L. The embedding remains injective jointly; additional
relations may only shrink the admissible spaces. Counting the
opposite weight instead gives the same result by signed permutations.

## Two independent readers

[First reader](ten_unrestricted_form.rs), [bank](ten_unrestricted_form.log):
enumerate every weight column and impose the four simple raises.
Modular elimination picks free coordinates; rescale the solutions
and verify all original raising rows over the integers. At length
9 the two systems have 11275 and 1862 columns and 31 and 16 free
coordinates. The nonzero free diagonals and modular pivots certify
complete bases. Other lengths in this file are exploratory only.

Project each relation to V_i with gamma contraction C to degree i
followed by the polynomial in EC killing all other components,
as in FREE-9592. E is the adjoint gamma wedge. Because V_i is
irreducible, annihilating the whole orbit means annihilating
every multiplicity coefficient. Solve for those annihilators;
embed each resulting coefficient tuple back into the respective
spinor-form degrees j by E^(j-i), the transpose of C^(j-i).
There is no independent rescaling between these two stages.
The projector polynomial on degree i contributes only a common
nonzero factor. Equivalently these are equations from a spanning
set of intertwiners into V_i, one per feeding species.

[Alternation](ten_raw_torus.rs), [output](ten_raw_torus.log):
choose independent bases of the polynomial images, checking
dimensions 16,128,432,768,672. Attach the remaining label and
set the symmetric part to zero, combining unordered pairs with
a plus sign, diagonal once. The following are full column ranks
modulo 1000000007. Prefix 91/93 means length 9 and head 3111/3333,
suffix 31/15 the allowed channel mask.

    head       4422 all       4220 without V4
    3111         58/58             244/244
    3333          1/1               28/28

The intermediate modular kernels here are reductions of the
equations, not presumed characteristic-zero null spaces. A
nonzero rational solution of the combined homogeneous system in
the original coordinates could be scaled primitive at the prime.
Its nonzero reduction would occur in the tested modular kernel.
The isotypic projections are valid there by the distinct EC roots
and invertible adjoint norms (the products of the nonzero roots).
No semisimplicity assumption on arbitrary modular modules is needed.

[Direct control](ten_torus_orbit.rs) instead reverses the columns
at prime 1000000009 and uses all raw alternating pairs, no V_i
decomposition of the allowed space. It applies signed coordinate
flips: the spin action is creator plus annihilator, its vector
action interchanges a null pair and negates the other seven axes.
On 3111 the [log](ten_torus_orbit.log) gives 58/58, then 403/404
before the V4 relations and 404/404 with them. The assertion at
the later 3333 block failed: flips alone give 36/38, not a
certificate. [Adding one short root](ten_torus_short.rs) gives
[38/38](ten_torus_short.log) on that block but only 249/252 on
the second. Those incomplete ranks are not exclusions. The final
[restricted two-step control](ten_torus_two.rs) allows zero, one
or two short-root actions, each acting on BOTH factors, pruning
only weights too far from the tested rows. It gives
[249/252 before and 252/252 after V4](ten_torus_two.log).
Here short roots act by creator or annihilator times parity on
spinors and their gamma commutator on the vector. This control
uses only necessary relation rows. The initial weaker controls
show why the group translates and the second-stage V4 restriction
matter. Larger uncompressed searches are not used.

This result concerns free components to discard before equations,
not the 256 nonzero-null states, the 583 ordinary origin
cohomology or the 329273 matched-image defect. Ordinary +2 and
raw -4 conventions are unchanged.
