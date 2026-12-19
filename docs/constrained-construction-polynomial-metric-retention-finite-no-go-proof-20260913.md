# Finite no-go theorem for unrestricted polynomial metric insertions

The ordinary-theta/formal-PBW bridge is sealed and independently audited.
This theorem concerns one ordinary scalar parent and an unrestricted tracefree
metric input, not other parents, constrained-only inputs, or compensators.

## 1. Degree, theta level and null radical degree

Let a Lorentz-equivariant source insertion be homogeneous of momentum degree
`d`, linear in the tracefree metric representation `H=20000` of dimension65,
and valued at even theta level `n`. Under the sealed regular cyclic bridge,
the complementary formal PBW degree is

    k=32-n.

At `p=v1`, a transverse screen metric has boost zero, so the source coefficient
has boost `d`. A formal word of radical degree `N` and total degree `k` has
boost `N-k/2`. Therefore every nonzero screen evaluation has

    N0=(32-n)/2+d.

This equation must be read only after the bridge has proved that the source
theta action, derivative dual action, physical momentum and formal labels are
in the same diagram. It was not valid under the failed v1 coefficient join.

Along the flat deformation `p(s)=v1+s w1`, its `s^j` coefficient has boost
`d-2j` and hence radical degree `N_j=N0-2j`. The scalar image row at odd degree
`N` has valuation `s^((N-3)/2)` relative to the primitive generator `m`.
Thus every allowed deformation term has the same total valuation

    s^j s^((N_j-3)/2)=s^((N0-3)/2).

In particular higher deformation terms cannot turn `N0>3` into a unit. When
`N0=3`, later terms have degree below3 and no scalar channel, so the leading
coefficient alone controls unit retention.

## 2. Words in the null stabilizer cannot lower the valuation

A radical charge or corrected null rotation has a constant piece raising `N`
by one and an `s`-multiple lowering it by one. Let `r` count only these
weight-one radical-charge or corrected-null-rotation letters, not active
Clifford or transverse Spin9 letters. After such a word, a term of final
radical degree `N` has coefficient

    s^((N0+r-N)/2).

Projecting that term to the unique scalar gives total valuation

    s^((N0+r-3)/2),

whenever parity and the scalar degree range permit it. Active Clifford and
transverse Spin9 operations have valuation zero. Consequently no word starting
at `N0>3` can produce a unit scalar class. This covers the full Lorentz/Q
generated image, not only the initial source vector.

For `N0<=3`, a short null-stabilizer word could reach degree3 without an `s`
factor. Those initial insertion channels must therefore be exhausted rather
than dismissed by the valuation argument.

## 3. Complete low-N inventory

The inequality `N0<=3` is

    n>=26+2d.

Since `0<=n<=32`, only `d=0,1,2,3` occur. Bosonic metric insertions have even
`n`. Hodge duality reduces the required upper theta levels to the already
validated lower exterior powers.

### Momentum degree zero

Levels `n=26,28,30,32` correspond to `Lambda^6 S`, `Lambda^4 S`,
`Lambda^2 S`, and `Lambda^0 S`. None contains `H=20000`. Hence there is no
degree-zero metric insertion with `N0<=3`.

### Momentum degree one

Levels `n=28,30,32` require a common irrep between

    V tensor H = 10000 + 30000 + 11000

of dimensions11,275,429 and the corresponding exterior-spinor inventory.
None occurs. Hence there is no degree-one insertion with `N0<=3`.

### Momentum degree two

Levels `n=30,32` use

    Sym^2 V tensor H
      = 00000 + 01000 + 2*20000 + 40000 + 02000 + 21000.

At theta30, `Lambda^2 S=00000+00100+00010`; at theta32 the target is the
scalar. The sole common channel is the scalar `p^a p^b h_ab`. It vanishes on
every transverse screen metric. Therefore it and all its source descendants
are zero on the physical graviton input.

### Momentum degree three

Only `n=32` remains. A scalar in `Sym^3 V tensor H` would contract five vector
indices using invariant tensors. Metric contractions pair indices and the
eleven-index epsilon cannot occur, so no scalar channel exists.

These statements use complete representation inventories, not a list of
guessed tensor formulas. Any polynomial insertion decomposes into these
homogeneous pieces plus pieces with `N0>3`, already excluded by valuation.

## 4. Theorem and exact scope

The sealed bridge and audited valuation transport imply:

> No Lorentz-equivariant polynomial source map from an unrestricted local
> tracefree metric field into the ordinary scalar parent has a Lorentz/Q
> generated image containing the constructed physical socle in its intrinsic
> null image fiber.

This includes derivative mixing, every polynomial momentum degree and every
theta level. It explains why the frame-local preimage exists while attempts to
turn it into an unrestricted polynomial metric lift acquire positive
mass-shell valuation or the wrong source variance.

It does not exclude:

- a map defined only on the transverse/on-shell metric quotient that has no
  polynomial extension from the unrestricted65;
- constrained compensators, enlarged or different parents, nonlocal inverse
  powers of momentum, or a full extension/gauge presentation;
- polynomial equations selecting the physical image, such as a correctly
  normalized super-Pauli-Lubanski constraint;
- the already proved physical socle in the full and actual constrained image
  fibers;
- an off-shell formulation in another category.

## 5. Bound evidence

The analytic receipt binds these exact premises:

- the sealed 32-label regular cyclic source bridge and its four-mode GPU receipt;
- the independent bridge, global sign, valuation, and low-`N` audit;
- the certified primitive scalar image generator and generic null socle;
- the certified actual constrained-source realization of that socle;
- the exact exterior character inventories used in the low-`N` cases;
- the outgoing scalar-row weight and mixed stabilizer audit.

The conclusion is a universal nonexistence theorem only inside the explicitly
defined class of Lorentz-equivariant polynomial maps from the unrestricted
tracefree metric `65` into the ordinary scalar parent. It is not a universal
nonexistence theorem for every common-parent construction.
