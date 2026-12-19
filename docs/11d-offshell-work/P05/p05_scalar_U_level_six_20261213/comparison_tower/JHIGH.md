# A scalar lift bound on J and a 1408 pencil

Under [JNORMAL](JNORMAL.md), a free image for J and H(t) would
require **14** Spin(11) scalars in M0 when Z=0. At a generic slope
at most **13** can occur. This rules out generic finite lines, not
all specializations. All finite slopes lose theta 25 and 27.

## Full inputs, not harmonic inputs

Work on the ordinary cubic cover as in [GD-ORIGIN](GD-ORIGIN.md).
Freeness splits the kernel over the momentum ring, not necessarily as
a charge module. Thus the fibre M0 embeds in N0 and its scalars lift.
No scalar is lost to incoming gauge at the origin, and the single
Tor scalar in the restriction formula is included. After averaging
finite jets, keep theta degree minus twice momentum order fixed at d.
The order r column space consists of invariants in

    (B3 + I3) tensor exterior^(d+2r) S tensor Sym^r V.

Here V in a symmetric power means the 11-vector, not the second
anchor of H. [Direct Weyl computation](jcharacters.rs) uses **all**
monomials of degree r in its eleven weights with repetition, including
the trace. [Dimensions](jcharacters.log), paired B3,I3:

    d    r=0    r=1    r=2    r=3    total    pure corrections
    25   1,1    2,3    0,3    0,0      10           2
    27   1,1    0,2    0,0              4           1

In particular neither summand has a theta-29 scalar. This table
includes any traceless quadratic contributions too. No later term
exists. The pure corrections come from the incoming differential
on order-one inputs, at theta d+3. By Koszul exactness at the
incoming terms in these high strands, their leading ranks are
2+1-1+0=2 and 1+1-1+0=1 (B2, ideal 55, spinor, scalar).
Applying the full momentum differential gives genuine solutions
with zero constant term since the equations kill gauge. We need
only these lower bounds.

## Constant-rank minor test

[jhigh](jhigh.rs) uses the [cubic frame](jscalar_model.rs) and
the literal U,V tables. The lowest dual evaluations of B3,I3 determine
the invariant tensors. Use the opposite weights and impose all five
lowerings; the modular nullities agree with the full character counts,
so the input parametrization lifts over the local integers by unit
pivots. The parity bilinear has entries (-1)^popcount(i AND 10)
on (i,31-i); its orbit gives eleven symmetric matrices. Act on
momentum tags by the negative transpose, applying the Leibniz rule
on repeated tags. In c(i)c(j) the j contraction plus its momentum
wedge acts first. A common change in momentum scale is an invertible
rescaling of jet orders. The [frame audit](jframe_audit.rs) reconstructs
and substitutes the dual word expansions over integers (common
denominators 10 and 2, respectively), with no Cartan words in V
[log](jframe_audit.log).

Use only rows marked false (H alone) in [25](jhigh25.log) and
[27](jhigh27.log). Column order is order, then B before I.
With masks read low bit first, the two 8-minors use column mask
255, row masks 255 and 383. Three B and five I columns bound their
degrees by five. The two 3-minors use columns 11, rows 7 and 11,
one B and two I, degree at most two. Reduction at 2147483647:
[interpolation](jmax.log) gives coprime pairs. The independent
[subset determinant](jminor_audit.rs) multiplies linear entries
directly, checks both leading terms are units, rejects sign and
omission mutations and finds Sylvester determinants 1629261670
and 2115258295 [log](jminor_audit.log). Hence the characteristic-zero
resultants are nonzero, with no degree-drop inference. For every
finite t the kernels are exhausted by the pure corrections. Neither
constant value can lift. Infinity is a separate pure line.

## Applying the bound

Project scalar constants to G at zero. J forces the [SCALAR-JET](SCALAR-JET.md)
cap of eleven on their images; the missing theta 25 and 27 remove
degrees 24 and 26, leaving nine. At most two further B3 scalars
are cycles. We allow **both** theta 5 and theta 11, without
importing the G+D obstruction.

For the remaining I3 kernel use the Lefschetz strings V13 and V3
of GD-ORIGIN. H(0 momentum) on I3 goes to another 1408. It is
a two-contraction operator commuting with lowering of weight -2;
the string lengths prohibit cross terms and each diagonal is a
multiple of lowering. Raising from theta 13 to 15 is an isomorphism
on these two slots. The [two probes](jscalar.rs) of the map back to
theta 13 have input determinant 100, with triangular output diagonal
683640-12600t and -62208+2304t modulo the same prime. The theta-5
control compares both contraction orders of evaluation (forward
versus transpose, not exchanged letters). See [log](jscalar.log);
the gd13.top input digest is in gd-origin-scratch.sha256.
Thus off the two possible symbol roots exactly the two bottom
vectors are in the I3 symbol kernel. The residues 27 and 1899/35
are not by themselves exact slope identifications. We obtain

    dim M0^Spin(11) <= 9 + 2 + 2 = 13.

This counts the same space as JNORMAL. A support excess with negative
scalar contribution or a singular I3 symbol needs additional testing.
