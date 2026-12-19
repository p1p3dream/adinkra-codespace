# Read-only audit: row quotient and the smallest generic diagnostic

This is a feasibility assessment, not a launched calculation. The source
P13 gates are separately sealed. No new GPU job is authorized by this note.

## 1. The finite quotient proposal is algebraically sound

For the actual Q-stable constrained source C over R=k[p], the Clifford
relations with central polynomial coefficients rewrite every word as an
R-linear combination of square-free ordered Q_I, |I|<=32. Thus the proposed
F_E=(E Q_I)_I has exactly the advertised kernel G_E, and right concatenation
of a Q followed by Clifford reduction gives polynomial matrices on the
observation coordinates. These matrices preserve im F_E and satisfy the
source relations there. No invertible momentum is needed for this argument.

If E is the complete covariant extraction, G_E is also Lorentz stable.
Using only the numerical45 highest row does not establish that property
unless its complete declared row orbit is part of the definition. At a fixed
nonnull momentum the matched45 and10 highest anchors can define their full
Spin(10) orbits without storing all55 rows; a single45 row is sufficient for
a NEGATIVE support witness for any larger extraction containing that row.

Since C is a kernel of finite polynomial matrices over a Noetherian ring,
it is finitely presented; so are the relevant kernels and images. This gives
abstract finiteness, not an explicit manageable presentation or degree bound.
Calling G_E a gauge submodule is a valid mathematical quotient construction.
Physical gauge equivalence, a local gauge-parameter complex, physical field
content and absence of unwanted constraints still require separate proofs.
The finite PBW observation does not answer those physical questions.

## 2. The existing inventory already reduces the generic problem

The bound exterior/Clifford bridge gives a65536-state minimal Fock space.
At nonnull momentum the actual source has multiplicity space of dimension
64191: remove the two inequivalent672 modules at q=+3/-3 and one line in
the two-dimensional trivial q=+8/-8 isotypic component. All other Fock
channels survive the two source constraints. This follows from the complete
character receipt plus the exact M,N kernels, not the theta-level inventory.

The remaining repeated equivalent types are120 at +/-6,770 at +/-4 and4312
at +/-2. Their multiplicity spaces have dimension two. The surviving trivial
multiplicity is one; every other retained type occurs once. A generic-simple
super-little-group quotient must select a single irreducible multiplicity
module, with multiplicity rank one. Nonzero support on two inequivalent
retained types already disproves generic simplicity. For repeated equivalent
types a two-copy rank test is necessary; two nonzero projections alone need
not be independent and could describe one diagonal irreducible copy.

Under a fixed Morita convention C_generic is S_Q tensor K. For the actual
restricted row family, contract the S_Q and output indices of its covectors.
Their span W in K* determines the row-generated generic quotient. Complete
Spin(10) closure makes W invariant. Its isotypic multiplicity ranks, not
ranks of arbitrary sampled theta slices, are the desired diagnostic.

## 3. Precise missing interface: dual Clifford quantization of extraction

The existing PBW producers quantize exterior SOURCE VECTORS. Applying that
same routine to row coefficients is not justified. The required object is
the functional r composed with Phi inverse, followed by restriction to the
actual multiplicity kernel. Its invariant pairing, grading and physical
normalization must be pinned first.

The already certified one-pair inverse supplies a tiny route. In one pair,
write r=(r0,ra,rb,rab) and use trace(F X) for the matrix functional. The
local bridge has m=+/-1 and gives

    2F = r0 I + 2m ra Ann + rb Cre + m rab (2N-I).

This is the inverse-dual, not Phi(r), and not its unscaled raw transpose.
Its16-fold graded tensor product has overall denominator2^16, with the
same sorted-pair Koszul convention as the bound bridge. Independently check
selected matrix cells against r(Phi inverse(matrix unit)); verify the actual
Q action, not merely D action. Before untwisting parity, the Clifford rule
is Q_a X = -alpha(X) d_a, with alpha the grading automorphism. Even D
constraints commute with this action, but silently treating Q as ordinary
right multiplication loses the parity factor.

The physical/dilated source uses the existing exact c=1+i convention.
To compare with old Clifford matrices, rows transform by composition with
T_c, while sources transform by T_c inverse. A homogeneous degree12 row
acquires c^12, an irrelevant nonzero scale for support but NOT for normalized
values. There is no reason to construct a giant exterior change-of-basis.
A16-pair dual-bridge convention certificate and a few selected cells suffice
as the prerequisite. This specific row interface is not yet certified.

## 4. Smallest honest finite screen after that prerequisite

Start with the q=+7 and q=-7 retained sectors. Each has dimension16 and is
one inequivalent chiral Spin(10) type. Both constraints vanish identically
on these sectors, so no dense source-kernel basis or scalar-projector product
is required. The complete existing Fock weight inventory identifies their
states directly. Compute the actual45 row functional restricted to each
sector using streamed dual-matrix cells, with independent local inverse
checks and a nonzero minor/value receipt. Do not infer support from the
ambient theta12 irrep label.

- Nonzero on BOTH sectors proves that the quotient defined by any complete
  extraction containing this45 row is NOT generically simple.
- Nonzero on one and zero on the other is only a screen, not a positive
  simplicity result. Other retained types and the10 anchor remain untested.
- Zero on both is a bounded zero and does not justify inventing new ambient
  descendants. The next inexpensive sectors would be q=+/-5, each a single
  retained560, only after reviewing the first screen.

The whole16-by65536 support block need not be stored. A GPU scan may stop
with an explicit nonzero cell for rejection; a zero claim must cover the
complete relevant cells or have an exact structural annihilation proof.
All global-categorical conclusions still require covariance, actual source
restriction and a declared complete E. A generic negative support witness
is much smaller than materializing2^32 Q words.

## 5. Ambient first descendants explain why bare1408 was too restrictive

The full31000 highest weight is(4,1,0,0,0). Tensoring with the minuscule
spinor gives precisely the dominant candidates with doubled orthogonal
weights

    (9,3,1,1,1), (9,1,1,1,1),
    (7,3,1,1,1), (7,1,1,1,1),

that is31001,40001,21001,30001. The first-Q image is a quotient of this
tensor product and can omit some of these constituents, but cannot create
a bare1408 constituent. Momentum contraction then gives the little-group
560 extraction; it is not a claim of a bareSpin(11)1408 source coefficient.
This is a representation-theoretic containment statement, not an exact
nonzero computation for each candidate.

There is also a direct Lefschetz containment. The original theta8 hook seed
is primitive: its highest first weight8 cannot occur at theta6, and Lambda
is equivariant. For primitive P8, contraction lies in P7 and exterior
multiplication lies in P9 plus L P7. Consequently Q transpose applied to
L^2 P8 lies at theta13 in L^2 P9 plus L^3 P7, and at theta11 in L P9 plus
L^2 P7. This excludes ambient P3 and P13 components of this descendant.
It does NOT exclude equality with another row after restriction to C, since
the defining D constraints mix theta degrees.

The sealed upper bare1408 zeros on Y reject those specific bare17/19 maps
as a realization of the surviving560 row on the whole current source.
They do NOT exhaust engineering-dimension1/2 or3/2 extraction maps. In
particular lower-theta rows in higher Spin(11) representations, dressed
with momenta, remain legitimate finite alternatives. Comparing the complete
weighted extraction span modulo the source constraints is a different gate.

## Evidence read

- `docs/constrained-construction-row-generated-gauge-quotient-gate-20260913.md`
- `docs/adynkra-11d-exterior-clifford-regular-bridge-proof-20260913.md`
- `cuda/primitive_scalar_exterior_clifford_bridge.cu`
- `cuda/primitive_scalar_pbw_rectangular_v1.cuh`
- `cuda/graviton_repair_ray_pbw_shared_v2.cuh`
- `cuda/fock_little_group_scalar_spectrum_v2.cu`
- `results/fock_little_group_scalar_spectrum_v2/device.json`
- `docs/adynkra-11d-smaller-graviton-two-constraint-proof-20260913.md`
- `docs/adynkra-11d-smaller-global-graviton-lift-proof-20260913.md`
- the new P13 split and upper-pair contracts, proofs and seals.

## 6. Preferred physical extraction: linearized Weyl curvature

The proposed alternative E=W_lin composed with the invariant-dual primitive
theta16 graviton extraction is better physically anchored than the
auxiliary45 row. It imposes no p²=0 or Euler equations. At nonnull momentum,
its nonzero stabilizer row module is54; the10+1 graviton directions are
annihilated by the Weyl symbol. The construction reviewer is separately
fixing the primitive-copy and invariant-pairing normalization, so this audit
does not assert a newly certified physical row.

The saved h0 source Clifford matrix is valuable input but is NOT already the
restricted extraction matrix. One must still implement the inverse-dual row
bridge, transport the declared invariant row, and apply the current K kernel.
In particular the previous nine source-shell minors tested possible direct
embeddings, not this quotient, and cannot be renamed as the desired result.

For this54 extraction the +/-7 screen proposed above for45 is inappropriate:
54 tensor16 decomposes as720 plus144, neither of which occurs in the minimal
Fock inventory. Hence both16 multiplicity sectors are invisible by an exact
selection rule. No GPU work should be spent rediscovering that zero.

A subsequent read of the already saved transverse h0 parity result makes
EVERY odd sector inappropriate for this54 row, including +/-5: h0 has no
odd input/output support, and its invariant-dual transpose preserves that
zero. Thus the earlier provisional odd-sector suggestion is superseded.

The correct small screen uses the complete |q|6 and |q|4 even sectors. Both
are fully retained by the current source constraints; the complete inventory
has no equivalent types at different absolute q. The normalized row bridge
simplifies to F_r=Phi(h0)^T/(4096 N), since h0 has degree16 and first doubled
weight4. Selected saved SOURCE matrix cells can therefore be reused only
after this inverse-dual identity and the output-index source restriction
are checked. The subsequent bounded gate and outcome are recorded separately
in `constrained-construction-weyl54-support-contract-20260913.md` and its
proof. This does not identify the scalar metric-gauge lift's particular120
copy combination or establish that G_E is physical gauge.
