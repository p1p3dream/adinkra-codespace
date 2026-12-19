# Parent dependencies: strict pairing and source changes

Local hand audit, 2026-12-14. **No blocking error found in either
argument under the stated comparison and resolution premises.** The
opposite presentation supplies a pairing of two different modules.
The curl supplies a change of source in the completed germ. Neither
result gives a polynomial identification of fields with equations.

## Receipt

SHA-256 of the two texts read in full and the direct manifests checked:

    201512bcc836b7e57cbcb9342e63f723eb73ced8b39c4af1a49c3799446404cb  OPPOSITE.md
    588d24a7e99a8807ee792687ab7ddbe1ca36239bddfe1acf88a18c35230bbf97  STABLE-END.md
    cdeaf8a9c1ba6eb0c21d60b35496b89bc6d0599b5ae8bf262e3d527ccdc19072  opposite.sha256
    277dfc2630cac724f7ca0b623f7087eca14997bf82233ba5af42ee704ae113f9  ray19.sha256

All 9 and 27 direct entries, respectively, matched. This checks file
identity, not transitive completeness or executable results. Other
key inputs read (paths relative to this directory):

    09d044edb61114e55e4ceaaced6f6f38f70a8d78a666c3523026b8e0b691e75b  ../../../../adynkra-11d-finite-koszul-comparison-20260913.md
    f113378bb66c31fff2032b7d3df26e8d015285a3c253f5c68d0579969727f9cf  ../../../../adynkra-11d-pure-spinor-finite-comparison-20260912.md
    afab4f99f1564033847284f3a18e17aebfa17a52e4fa81413685024732c1bf6a  ../../p05_117_origin_ordinary_comparator_20261209/README.md
    49ee33b89e1acea905332b0d791f4af99f22f6bf4c84b829a8be29a9385b5bd2  ../../p05_117_transverse_restriction_20261212/regular/strict_parent/README.md
    2a18b2d0dd5771b02d62470e35f278c82b29e764ed1d3318e62aea8943ebf94d  ../../p05_full32_pure_spinor_full_first_normal_transport-20261203.md
    13587c07f93b3f5880356f88343329921e6499df29a6516be735e0e2df09a679  WAVE3.md

No solver, verifier script, rank job or physical probe was run. The
curved identity, graded Betti completeness, ordinary symbol data and
archived character computations are inputs, not fresh certificates.

## OPPOSITE.md

### A. Contract

For the gravitational ideal (eleven vector quadrics), the incoming
cokernels are N = coker D2(p) and R = coker D4(-p)^st. The pairing
uses **R(-p)** against N(p) and D3(p), before imposing equations.
Separate the origin fibre, the generic fraction field and the local
momentum resolution. No claim of perfect pairing on the whole origin
fibre or of a charge-equivariant component cancellation is needed.

### B. Upstream trace

The strict-parent README defines D and Q. The finite Koszul comparison
maps components **into** the scalar complex. Its two finite bounds
come from raising theta degree (33 steps) and resolution index
(10 steps). Specialization at zero uses the latter resolution's
exactness, not arbitrary base change of a quasi-isomorphism.
The ordinary comparator specifies the gradients, wedge strand and
transpose identities. [NEUTRAL](NEUTRAL.md) sections 2 to 4 and the
last section of [MARGINS](MARGINS.md) supply the shifted-character
test. The separate chart calculation uses the spinor exterior model
in [PURE-CHARGE](PURE-CHARGE.md), not that character test.

### C. What was checked and result

* **Signs and kernels (lines 13 to 35).** Two odd dual actions on a
  homogeneous functional give minus the reversed product, hence
  minus the inner bracket. At inner momentum -p this gives the
  desired bracket at p. After suspension D3 is even, so the two
  Ward terms cancel. D3 D2 = D4 D3 = 0 kills the relations. Over a
  fibre the right kernel is ker D3 / im D2; the left one is
  Ann(im D3) / Ann(ker D4), dual to H4. The induced quotient pairing
  is evaluation on im D3.
* **Tail and rank (37 to 69).** Sorting the resolution table by
  internal degree minus resolution index gives
  1,11,66+32,231+352,352+231,32+66,11,1. Cancel units on the
  whole local complex first. Each term is finite with only adjacent
  cancellations. Projection of the comparison onto the minimal block
  is invertible termwise by reduction modulo the maximal ideal.
  Dualize termwise, then cut: a severed middle unit contributes only
  a free slot. The surviving reverse arrows are the gradients
  (injective over T) and wedge by p (Koszul exact at the parameters).
  Thus positive momentum Tor is 98,11,1 and then zero, not an infinite
  sequence. For N the same argument gives depth at least 11-3 = 8
  at zero. Off zero, contraction against a covector dual to p splits
  the wedge strand and the gradients retain full rank. With the
  polynomial comparison this gives local freeness there, hence
  torsion-freeness and reflexivity; it does not force an injection
  to remain injective on a null fibre.
* Generic perfection uses the ordinary non-null symbol, not just
  equality of ranks. The incoming alternating count is
  5632-517+32-1 = 5146 regular units. With S_j = binomial(31+j,j),
  the next Hilbert counts are S4-11 S2+66 = 46618 and
  S5-11 S3+66 S1-32 = 313248. The opposite first layer therefore
  has size 32(46618)-313248 = 1178528, agreeing with
  [opposite.log](opposite.log). The two charge heads already differ.
* **Syzygy (71 to 124).** In the cross-character equation put the
  free-third-syzygy N on the starred side. Its C vanishes. The
  coefficient at -4 of the factor after division by f is then
  nonpositive, but equals b_R. Hence b_R=0, b_N=1 and
  C(R)=u^(-3) f. The unshifted dimension is 4 times 2^7 = 512.
  The log's binomial row is a consequence of this formula, not a
  rank computation. Independently, right exactness at the third
  syzygy gives the dual of ker d7 on the fibre. For the Koszul
  argument use the unsuspended contractions, so d+Q_z really is
  (lambda+z) partial_theta. Above degree seven remove a leading
  d-cycle by a primitive one degree lower, both for cycles and for
  primitives of boundaries. At degree seven the leading term must
  lie in ker d7. The remaining quotient in degrees zero through six
  is acyclic by contraction with nonzero z first.
* On the vacuum chart, complementary word degrees must sum to 4,5,6
  for creation, parity and contraction respectively. After removing
  degrees one and two this leaves five linear degree-four slots,
  one linear degree-five slot and the quadratic triple-word terms.
  Using the signed Pfaffian identification in [slice.log](slice.log),
  a unit skew pair leaves three independent residual entries, giving
  2^9. At the zero skew matrix the positive homology of the Pfaffian
  complex can only be supported at the vertex in the ten-entry ring.
  The first injection and successive cokernel depth bounds 9 and 8
  exclude it. Thus (1+5+5+1) times 2^6 = 768, or 12 vacuum slots
  at polar rank six. This checks the reduction and totals, not a
  replay of every signed coefficient.
* **Projector (126 to 153).** Dual multiplication embeds the first
  relations. Depth at least 32-9 permits two successive regular
  linear forms. Reducing y P4(xv) = x P4(yv) modulo x forces
  divisibility by x. Comparing with any linear form and cancelling
  x gives the next intertwiner. Iteration makes the head scalar.
  A zero-head idempotent raises the finite radical filtration at
  the vertex, hence vanishes there and on the local summand by
  Nakayama. Apply this to the complement for head one. The separate
  proper generic sector uses the strict-parent census as input.
  Clearing denominators gives a submodule, not a regular projector.

**Result:** the pairing and local parent properties check conditionally.
The origin radical has 66+165+352 = 583 dimensions per side; this is
not the dimension of either entire field fibre.

## STABLE-END.md

### A. Contract

Work in the complexified completion, with even Spin(11)-covariant
strict H-maps of N. Stable means modulo finite **H-free**
factorizations, not arbitrary T-free ones. At the generic null prime
the claim concerns the restriction from W, not a description of the
whole automorphism group. The mixed test fixes an actual surjection
to a T-free target.

### B. Upstream trace

[README section 1](README.md) and [LIFT](../gauge_rigidity/LIFT.md)
give the right Ext calculation and top PBW pairing. The linear strand
and [cubic receipt](../minimal_tower/cost.log) give the generator
types. [PROJECTOR](PROJECTOR.md) supplies the complementary-word
argument. The component inclusion of [RAY-QUOTIENT](RAY-QUOTIENT.md)
and first-normal transport above give representatives and null
dimension. [WAVE3](WAVE3.md) supplies the radical socle argument;
its closing link back to STABLE-END is not needed in that argument.
[MIXED](MIXED.md) supplies the wave-killing criterion, and
[RAY19](RAY19.md) and [VOLUME19](VOLUME19.md) the conditional
profile-20 interpretation.

### C. What was checked and result

* **Homotopies (24 to 71).** Complementary PBW words give unit
  diagonal blocks by length, so underlying T-duality computes Ext
  into H without inverting p. The dual wedge complex gives E3=k,
  E2=0 and no E1 there. Spinor gradients leave constants. Symmetric
  gradients impose p_i e_j = -p_j e_i; commuting the two momenta
  and interchanging indices three times kills quadratic multiples.
  Thus E1 has V, Sigma and a momentum layer 55. Nonzero momentum
  on V forces both charge arrows V to Sigma to 55. A return to V
  would repeat the multiplicity-one V indefinitely in the radical
  filtration, impossible on this finite-length module.
* Subtract the scalar on P3. E3 and E2 now permit killing f3 and
  f2 successively. The only invariant obstruction at f1 is the
  common 55 of Gamma2* and E1. For the spinor-valued cocycle s,
  s d2=0 preserves the cleared f2. The class of d2 s on that 55
  is the inclusion into the symmetric spinor pair followed by the
  nonzero charge projection onto the unique 55. Multiplicity one
  makes the composite nonzero; the suspended generator and spinor
  class are both odd. Removing this class and its remaining boundary
  leaves f0 d1=0, hence a factorization through P0. The identity
  survives on Tor3, unlike every such factorization.
* **Units (73 to 80).** At zero multiply a relation by the 31
  complementary letters. This kills the volume on all cubic
  generators. On a free target the kernel of that volume is exactly
  the radical. Thus a free factorization acts trivially on the head;
  a nonzero scalar makes the sum surjective by Nakayama and injective
  by finite generation over the Noetherian base. No global nilpotence
  assumption is required.
* **Socle (82 to 91).** At nonzero null momentum the incoming
  resolution remains exact in positive positions. Over the finite
  Frobenius fibre its successive free or projective injections split,
  so taking the common radical kernel is exact. Read the resulting
  maps by radical count j. With no radical theta, the all-active
  cubic is 128+672, whereas the quadratic is 9+126. Against the
  active simple 44+84+128 this leaves one invariant multiplicity
  at j=0, untouched by gauge. At j=3 there is no quadratic source.
  In WAVE3 the possible outgoing overlaps 44 and 84 are both
  removed by the mixed relations: on 44 the endomorphism slot is
  absent; on 84 the required norm identity would average to
  6(2/18)=2/3 instead of 1. With the ordinary null dimension
  (55-11)+(120-36)+(320-192)=256, the closed j=3 simple exhausts W.
  Thus W and W0 are distinct, not two names for the same wave.
* **Curl (93 to 149).** Lift the return through P0. Top PBW
  evaluation on every h determines its incoming map from the row
  tau; replacing h by h a proves strictness. The component row
  kills the gradient, so its constant term kills every vector-spinor
  by reading each coefficient of p. Bosons have no spinorial target.
  For the transverse 128, boost +1 becomes 1+2l at order l, leaving
  only l=1 at height +3. Its Z occurs once. This argument applies
  to every h w since W is charge-stable. Equivariance extends it
  from a null frame to the generic null point, degree by degree in
  the completion. The output is killed by radical charges, hence
  has no radical theta and lies at j=0.
* The underlying component projection exists by the whole-complex
  cancellation above, not by a strict splitting. The curl kills
  p tensor epsilon. Its gamma trace on a physical representative is
  slash(p) psi_nu minus p_nu gamma-trace(psi), hence zero. A nonzero
  transverse psi has nonzero p wedge psi. This lands in the 1408
  (55 times 32 minus 11 times 32) in Gamma3. Evaluation at h=1
  detects a nonzero coinduced map before gauge. Its invariant copy
  survives by the j=0 check. Simplicity gives W isomorphic to W0,
  and the single allowed order and multiplicity give uniqueness
  up to a constant on W.
* **Consequence (151 to 178).** Restricting a source automorphism
  gives a times inclusion plus b times e, a nonzero. Conversely all
  such sums are units by the head argument. Thus cancellation by
  source change requires pi|W = c (pi e)|W; use 1-c e for sufficiency.
  If pi e vanishes on W, pi must already kill W. For profile 20
  the archived kernel dimension is one ([exact log](ten_v19exact.log),
  masks 20 0). The height-three Z after radical volume generates the
  indicated simple; equivariance forces the unique invariant line
  in the source multiplicity to map nontrivially to it. Below height
  19 the same volume image vanishes by 3+16=19. No existence claim
  follows from the mask.

**Result:** the local curl arrow needed in
[ACTUAL117-CHECKS](ACTUAL117-CHECKS.md) does not require the full
stable-endomorphism classification. Its construction and survival
check independently of that classification. This does not verify
the separate deletion map, its rank, or an integral identification
of its image with a selected lattice.
