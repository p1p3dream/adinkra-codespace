# Null dependencies: local source and receipt audit

**Scope.** Static review and small arithmetic checks on existing receipts only.
No solver, bank regeneration, physical computation or new rank run. "Matches"
below means agreement with the cited data, not an independent proof of its
production. The three statements concern different maps.

## 1. [NULL-ORDER](NULL-ORDER.md)

**A. Contract.** Characteristic zero, generic divisor DVR O at q = p².
N is the ordinary cubic cokernel before equations. U includes *all* copies of
both generic 117 multiplicity types, L = N intersect U. The question is the
least power of q extending the scaled identity of L to an even charge-linear
map N to L, not the pole of a specified covariant projector.

**B. Upstream trace.** The strict parent's
[README](../../p05_117_transverse_restriction_20261212/regular/strict_parent/README.md)
and [AUDIT](../../p05_117_transverse_restriction_20261212/regular/strict_parent/AUDIT.md)
supply the rational joint isotype, signed incoming resolution and punctured
freeness under the polynomial comparison premise. The rational Casimir
descent is in README, not proved by the character logs. The top-theta
triangular basis makes those four terms H-free.
[LIFT](../gauge_rigidity/LIFT.md) uses complementary PBW words, not a
nondegenerate trace at null: the top-coefficient pairing identifies H with
its O-coinduced dual. Thus positive Ext into H vanishes for O-free modules.
The successive syzygies are O-free over the DVR, so splitting the finite
resolution from the left makes N projective. No origin projector theorem is
needed.

**C. Checks and result.** Both census logs report 43 copies per sign.
The coefficient Euler sum is 5632 - 517 + 32 - 1 = 5146. On U the central
sign after removing the charge implementer is negative on both types:
the twisted trace is -2 × 43 × 560 f = -48160 f, not the field dimension
3156213760 times f. The quotient diagonal is zero; no rotation symmetry of
the retraction is needed. On free terms the twist tests the volume only:
for an intermediate blade one of the included/omitted conjugations negates
the trace, and an omitted generator handles the scalar. The sixteen
valuation-one directions give t^16 = q^8. Trace additivity on the lifted
resolution forces q^8 to divide f. This uses the actual multiplicity trace,
not the observation in null_order.log that q^7 misses 17 × 65536 blades.

Conversely the normalized split matrix order R has q^8 R inside the
extended order. In a free ambient summand the saturated intersection with
U splits over R by matrix units and DVR freeness. After scaling, intersection
with the original lattice gives L by the summand property. Parity averaging
and faithfully flat descent of the Hom cokernel suffice for existence.
**The order eight argument holds with the stated inputs.** I did not
regenerate the census or establish the finite comparison itself.

## 2. [GD-WAVE](GD-WAVE.md)

**A. Contract.** On the ordinary null trait, D is the second 4224 detector
via 17160, not the ghost differential. The target is the actual image of
(G,D) tensored with the residue field. Vanishing in the ambient target
alone is insufficient. The conclusion is conditional on the generic
kernel calculation and the null minor, not origin freeness in [MIXED](MIXED.md).

**B. Upstream trace.** [ORDER2](ORDER2.md) gives the outgoing factorization;
G kills the ideal source. [G-LOW](G-LOW.md) uses the generic Cartan
comparison ([SCALAR-JET](SCALAR-JET.md), section 1), and
[GD-EXACT](GD-EXACT.md) uses the joint rows and exact kernel receipts.
The [count-three argument](../../p05_full32_cartan_physical_null_reduction-20261203.md),
[compact panel](../../p05_full32_cartan_compact_panel-20261203.md) and
[boundary minor](../../p05_full32_cartan_boundary_minor-20261203.md)
supply a Cartan primitive in the relevant sector. Subtract its incoming
lift to get a closed ideal representative. This needs neither uniqueness
nor the equation-side first-normal isomorphism.

**C. Checks and result.**

* Recomputed the determinant of the archived six-row JSON minor by signed
  products: 589824, matching the six-dimensional target. I did not reconstruct
  the cochains. Independently summing the 126 g_char.txt and 79 mix_support.txt
  rows by D5 Weyl dimensions gives 88670210 and 12912594. Interlacing with
  4000, 2220, 3111, counting a nonzero last sign twice, gives (145,256,394)
  and (89,91,170). Hence the projected generic rank is at most 795 - 350 =
  445 by inclusion, not by assuming the ideal exhausts ker G.
* **Upstream text discrepancy:** G-LOW.md:27 describes the Cartan cubic
  as Sym³ S minus (V + exterior² V) S. For the eleven-vector this gives
  5984 - 66 × 32 = 3872, not 4224. g_char.rs:124-148 subtracts only
  exterior² V times S net, giving 5984 - 55 × 32 = 4224. Use the latter
  character; the table sums above agree with that convention.
* Matched each count 3 through 18 in gd_witness.log to the final column
  count and rank of its jet, continuation or complement receipt. All
  recorded pivot products are nonzero modulo 2147483647. Total: 971
  columns, rank sum 445. The cover counts give
  2 × (16 + 128) + 2 × (3 × 16 + 2 × 128 + 432) = 1760.
  The source and detector code distinguish the insertion from the outer
  index and apply the insertion first. The radical count shift j to j-1
  separates these minors. Lifting highest vectors needs the full modular
  nullity to agree with the rational multiplicity, not just that many
  independent vectors satisfying raising equations.
* **Reproducibility limit:** gd-banks.sha256 names 25 highest files and
  16 column files relative to scratch, not present at those names here.
  gd_witness.rs:162-169,219-254 recomputes 33 columns at count 5 but
  reads 938 saved outputs, skipping their source labels. The reverse
  pivots test the saved matrix, not whether all columns are genuine.
  gd_resume.rs checks the 35-column prefix for count 9 by index and rank
  29, not by re-evaluation. A stronger check would bind each saved column
  to its lifted highest input and compare it to the alternate evaluator
  with the row factorial accounted for. No such replay is claimed here.

Given the minor, a unit block of size 445 has zero Schur complement over
the fraction field and hence the DVR. The closed representative lifts
into the joint kernel; active matrix units restore the whole simple. The
generic-divisor descent needs the translated transverse family or a flat
local DVR extension, not specialization along an arbitrary fixed line.
**The implication checks out; the lower certificate remains receipt-dependent.**

## 3. [VOLUME19](VOLUME19.md)

**A. Contract.** A strict equivariant deletion free over the momentum ring as in
[FREE-DELETION](FREE-DELETION.md), with maximum doubled height exactly 19.
Here T is the top, L = X T is its actual first image, D the generic
multiplicity dimension. None denotes the lattice or detector above.

**B. Upstream trace.** [SPIN12-GATE](SPIN12-GATE.md) and
[SEVEN-LEVI](SEVEN-LEVI.md) fix the cubic head and its extreme slices.
[TOP-FOUR](TOP-FOUR.md) supplies the two-layer restriction,
[SIX-GRID](SIX-GRID.md) the cubic on the return, ten_ladder.log and
[HIGH13](HIGH13.md) the two graphs. Only the height shift from
[LONGITUDINAL44](LONGITUDINAL44.md) and the radical count convention
from GD-WAVE are needed for the last argument, not the 445 rank or
the order-eight splitting.

**C. Checks and result.** Height 3 + 16 forces a pure raising volume.
On the indexed dual the transposed volume is injective on the top.
Differentiating the square for an anisotropic label gives a contracting
homotopy; lifting the top dual from height 18 gives a free 17-letter
block by the socle test. Its positive heights and reflection are disjoint.
Likewise T, L and X²T lie in the raising-volume image by anticommutation;
the kernel on L for one unit label is exactly its image of T. Thus the
three spaces have total dimension at least twice dim L. The free
16-letter block and reflection give D >= 4 dim L. Surjectivity of the
indexed raising map follows by omitting each raising letter in turn;
L lies in its kernel. This is why the layer surplus pays for L.

The quadratic trace removes one scalar; the cubic trace removes a 16.
For the disputed possibility of a vector-only harmonic Z tensor the
gamma contraction gives 16 times the largest norm bounded by nine times
that norm. Hence the four-form coefficient cannot vanish. On mixtures
the linked relation is relaxed, not imposed by the mask pricing.

Checked weighted symmetry, row sums and Casimir moments on both graphs.
The two mask readers share the same construction apart from prime and
reporting, not two independent graph derivations. Recomputed the eleven
height-10 prices and two height-11 prices by interlacing and Weyl products;
summed the logged masks (10, 4 and 260 combinations), sharing 2222 and
4222 only once. No modular elimination was rerun.

| Top | minimum dim L in relaxation | height 11 | height 10 minimum | total |
|---|---:|---:|---:|---:|
| Z | 128 | 299904 | 186363 | 486267 |
| B | 6468 | 1365728 | 7236306 | 8602034 |
| Z+B | 3902 | 1665632 | 4339908 | 6005540 |

Mask 20 gives 84 + 44 = 128. Each anisotropic X(q) maps T onto L,
so its square forces X(q)L = 0 at the vertex. Linearity extends this
to every label. The ray shifts leave only the linear return on L.
For count zero before imposing the active trace h, d² = u h with u a
unit after ray inversion. From dv = h w, cancellation gives u v = d w;
w is quadratic for a cubic v. Thus these preimages do not detect the
wave. **The prices are conditional lower bounds.** An ungraded quotient
need not preserve counts; a 256-dimensional ray block does not settle
the wave gate.

## Receipt identity (SHA-256)

Direct entries matched in null-order (10), gd-wave (36), volume19 (13),
projector (10), gd-first (7), gd-exact (21), gd-window (6), mixed-low
(38), g-low (26) and high-gd (12) manifests. This checks nested manifest
bytes where listed, not all transitive scratch payloads.

```text
96c269cb770c3986a3101dd65cd0abf032784b15f7537330b6d105b01816a361  NULL-ORDER.md
74115c28d902cf90bc64fcd0f3d3006d29c44886d04bb839242c7690d39b6aec  GD-WAVE.md
f7d36c3ca36833b5b8e007a8006472cdae50d4ac64536dc80e8557d63d0a721d  VOLUME19.md
61fa6bea51d814d32a81a5b6cdf4c97c5db2d4802a25b5552d8fddbaa2001ff5  null-order.sha256
daa7a4244bd03b7c6be938952493f841b43e95cc2623ed9cf3ebf2123f93e0dc  gd-wave.sha256
6416388338423f681aa5c986e4bbe97ace30278f2282af6bd7141304d3eedb96  volume19.sha256
c15295cbe6a084f54618bbdaf9577716b6b8b5cc683a317cb8aa1e101920b98e  ../gauge_rigidity/LIFT.md
b4c072ee64a9e1c8510dad26a0a6b3a693c5f3d0283645c5c1a7c420911dff08  ORDER2.md
b313e9486ab5986bbb5ca54d0667efde4bca45fc9d914e10184744ba5d31a2a4  MIXED.md
5381b1c3770febf51e99fb06deaef6e2b36ec8884fff0c42dbf504dd66614947  SCALAR-JET.md
d3f87de2e7d3a06a74a517fcd79807147b037c60cfc2a07f996c39e86196c056  ../../p05_full32_cartan_physical_null_reduction-20261203.md
f2634e9934ee53d5cb76bcdda3b6fc6de44db47eb2ef09b5d7ecbc139ca9bc27  ../../p05_full32_cartan_compact_panel-20261203.md
affb4db62273381a175b5cf7323306591bc8c51b50f77b6fbbbce7d293d0bb39  ../../p05_full32_cartan_boundary_minor-20261203.json
ebe3bff9a846ec148d20d24cf158aee6e7adc563c875ce050d35bd5351e083a7  FREE-DELETION.md
4cad90ddab6605b276f54ceb5c7ce1b03a48200fed6614d83e47ce5a2ac8a14c  SPIN12-GATE.md
45d02972549aa0e19daa883f48df411a707d9206d40fb4e0a9d43cc56daac013  TOP-FOUR.md
a0794a474c0858afe4c3ac1ca5b64064f3c2ae54c2ef7edd365c0215f23d2539  LONGITUDINAL44.md
```
