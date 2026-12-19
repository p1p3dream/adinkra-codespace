# The canonical incoming field module has no strict local projector

Let N be the linear pure-spinor field module **after incoming gauge,
before equations**, as in [the comparison](README.md), not the single
117 massive character. Work over the formal eleven-momentum ring T
in characteristic zero after complexification. Let H be its order
on the 32 supercharges with the usual degree-dependent suspension on
the incoming complex. Retain the stated polynomial resolution and
finite comparison premises for N.

**Theorem.** Every H-linear idempotent on N is zero or the identity.
Even a projector that is not required to commute with rotations is
excluded. Here H-linear means commuting with all charges, not merely
commuting on the kernel of the equations. This also excludes polynomial
projectors, since a finite module over the polynomial local ring embeds
in its completion. For a global polynomial map this conclusion applies
to the germ; a summand supported away from the origin would not be
detected by completion alone.

## Linear data, not an average of projectors on the fields

For any M in [the same symbol class](UNIVERSAL.md), including the
nonzero spinor-to-two-form arrow, write D_i for Tor_i over T with the
residue field. The positive spaces are

    D3 = k,     D2 = V,     D1 = Λ²V + Σ + V.

For an H endomorphism f take its maps f_i on these spaces. Naturality
of the linear parts of a minimal T resolution gives

    b_i f_i = (1 tensor f_(i-1)) b_i                 (i=2,3).

In addition f_1 commutes with every induced charge. The following
nonzero arrows link all five multiplicity-one slots:

    k  --b3-->  V  --b2-->  Λ²V  <--Q--  Σ  --Q-->  V.

Labels on the first two arrows include momentum indices. Their
coefficient images are nonzero by the gradient and wedge symbols.
The arrow to Λ²V is the [linear resolution arrow](ARROW.md) on N.
For the other, use [the edge of Ext¹](README.md): its image in
D1* is V + Σ, and the charge V to Σ there is nonzero. Indeed the
momentum action on V is nonzero, while the only possible first charge
image in Ext¹ is Σ. The image survives reduction since m Ext¹ is
Λ²V. The edge is evaluation of a cocycle on the reduced minimal
resolution, hence natural also for each T-linear charge operator.
Dualizing yields the indicated Σ to V component. A simultaneous
suspension sign cannot change nonvanishing.

Average the **finite linear data** f_i under the compact spin group.
The naturality and commutation equations are linear and stable under
simultaneous conjugation: for charges this uses the entire space of
labels, not one fixed label. The averages need not be idempotents.
By Schur's lemma there is one scalar per slot. The four arrows make
these five scalars equal, say to λ. Trace is unchanged by averaging:

    (tr f_1, tr f_2, tr f_3) = λ (98, 11, 1).

If f is idempotent, its actual action on the one-dimensional D3
forces λ=0 or 1. **Characteristic zero** now lets the traces
determine the integer ranks of the original idempotents. One of
f and 1-f kills every positive Tor. The associated summand P has
Tor₁(P,k)=0; a finite minimal free presentation over the local
momentum ring, or Nakayama on its relations, gives P free over T.
This part does not use finite projective dimension over H.

## Why the momentum-free part vanishes for N

Apply the [coinduction lift](../gauge_rigidity/LIFT.md) to P → N.
Because P is T-free, its positive Ext into H vanishes. The kernel of
the canonical field cover has a finite H-free resolution, so the
inclusion lifts to the cover. Modulo m the cover is free over the
exterior algebra on 32 generators. Its socle consists of top words,
all killed in N/mN: multiply a linear incoming relation by the 31
complementary letters to isolate the top word times a cubic generator.
Cubic generators are spanned by linear times quadratic ones. Thus the
inclusion kills the socle of P/mP on reduction. A nonzero finite
exterior module has nonzero socle; a split inclusion stays injective.
This proves P=0.

Equivalently P has finite H-projective dimension as a summand of N.
The last nonempty positive term of a finite minimal resolution would
give nonzero Ext into H by reduction modulo its radical, contradicting
coinduction. Thus P would be H-free, also excluded by the top word.

## Controls and limits

[Exact tests](projector.rs) and [output](projector.log) check the four
linear scalar constraints and edge deletions. Deleting the form arrow
gives the two complementary proper masks 7 and 24, precisely the
[split alternative](README.md). This is a consequence check, not a
new calculation of the arrows.

In [4D old minimal](OLD-MINIMAL.md), D3 is absent. Do not infer an
integer scalar from averaging the eight-dimensional D1. Instead the
skew relations of the metric symbol force the D1 vector block to be
scalar: 1 tensor A must preserve the exterior square. Its component
to spinors is zero since the spinor gradient has no such kernel.
Using the actual four charge matrices from the archived table, the
linear constraints on an arbitrary 8-by-8 map have rank 47; all eight
diagonal entries agree. The complementary 17 parameters are the
scalar and arbitrary spinor-to-vector entries, which indeed commute.
Hence a projector still has rank 0 or 8 there. This does not force
the physical old-minimal module free over the charge order. In
particular the known T-free but H-nonprojective kernel survives.

The theorem is **indecomposability**, not simplicity. It does not
exclude a proper nonsplit submodule. With infinite H dimension one
still has the positive-Tor dichotomy but not the last lift to the
cover of an arbitrary M. There is no change to the 256 nonzero-null
wave, the 583 ordinary origin, or the distinct defect 329273.
