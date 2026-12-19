# Complete algebraic flux times three-gravitino Noether identity

## Statement and scope

For the bound component action S_P=psi^T Mhat(F)psi/8 and S4=(W+X)/2,
and the hatted-connection/hatted-flux transformation with its previously
required symmetric-vielbein Lorentz compensation, the complete algebraic
F epsilon psi^3 coefficient of the Noether variation vanishes.

No free Euler equation, gamma trace, transversality, physical-state gauge
or Bianchi restriction on this algebraic F slot is used. This is a new
verification of one remaining sector of known component dynamics. It is
not a new theory of gravity, a five-gravitino theorem, nonlinear algebra
closure, or a solution of Gates's scalar-superfield reduction problem.

## 1. Exhaust the terms at this field and derivative order

At a point choose flat frame and constant F, psi and epsilon jets. The
sector is linear in F and cubic in psi, with no derivative of these jets.
The Pauli action contributes its metric/frame variation and its fermion
variation under the quadratic-fermion correction. The quartic action
contributes its fermion variation under J6(F)epsilon/6.

The Einstein/flux kinetic and Chern-Simons variations belong to other
field orders, such as F^2 epsilon psi. The ordinary derivative RS term
and variations of dA carry differentiated jets and do not contribute to
this algebraic order in the chosen normal frame. The hatted connection
and flux contact terms are already included in S4, rather than added a
second time. The fixed candidate transformations contain the previously
specified quadratic fermion correction, not an untested additional term.

All terms of this declared sector are consequently those in the contract:

 24 B_metric +12 B_compensator +4 H_hat +QW_F +2 QX_F =0,

with the common denominator192 suppressed and full cyclic antisymmetrization
in the three fermions. The five contributions remain separately available
in the pilot payload.

## 2. Determinant and frame differentiation

Mhat(F) has six contravariant vector slots: two contracted with coordinate
gravitini and four with the fixed coordinate four-form. In symmetric
vielbein gauge delta e_a^mu=-eta_mu h_a,mu/2 at the flat frame. Therefore
the metric variation differentiates every one of these six slots, and
also the determinant through tr(h)/2. This gives exactly V8 in the contract.
When a flux slot is replaced, sort the resulting four-form with its sign;
a repeated axis contributes zero. These operations are done on the actual
bound Pauli matrices, not a gamma-traceless or physical restriction.

The spinor Lorentz compensation is independently included. Its canonical
Pauli pair coefficient is the antisymmetric part of Gamma_ab^T Mhat.
Omitting it would test a different transformation in symmetric frame gauge.

For W and X, substitute J6(F)epsilon into each bilinear and antisymmetrize
all three remaining fermions. An independent audit directly substitutes
four formal Grassmann generators into the original bilinear products and
enumerates all24 permutations. It checks2048 coefficients on1024 selected
nonzero pilot samples;737 have nonzero W and946 nonzero X. Both normalizations
agree. A changed coefficient is detected on all1024. This audit validates
the differentiation/sign route; completeness comes from the full sweep,
not from these selected audit samples.

## 3. Complete component coverage at one nonzero four-form

At F equal to the increasing unit four-form0123, the full calculation
checks all32 parameters, every first gravitino component, and all61776
canonical pairs of the other two. There are695844864 oriented rows,
including repeated-index zero checks. Among them230630400 have the three
fermion indices strictly increasing and are the distinct cubic coefficients.
Every one has zero residual.

The residual is a Lorentz-equivariant linear map from Lambda^4 V to the
space of parameter/cubic-fermion coefficients. Since the latter slots are
checked completely, zero at this F means the map annihilates this vector,
not merely one scalar evaluation of it. Lambda^4 of the complex11-dimensional
orthogonal vector representation is irreducible. Thus its nonzero vector's
Lorentz span is the whole representation, and the kernel contains all F.
Equivalently, rotated decomposable four-forms span the four-form space.
This is exact representation coverage, not extrapolation from a favorable
physical polarization or from a single numerical momentum sample.
Local-frame covariance transports the algebraic identity to any invertible
vielbein with the same bound component conventions.

## 4. Exact GPU arithmetic and receipts

Four int8 tensor-core products generate the raw pair contractions. All
39716864 packed factor entries are guarded; the observed maximum is48.
Each inner product has length at most1216. Even the conservative packing
bound1216*127^2 is below2^31, so integer tensor-core accumulation is exact.
Every one of2783379456 raw outputs is independently recomputed using integer
DP4A arithmetic. All comparisons agree. Final accumulation uses guarded
signed64 intermediates, with observed maximum144 before antisymmetrization.

Changing the W coefficient produces9484032 oriented nonzero residuals.
The full producer explicitly exports the identity outcome separately from
its diagnostic execution outcome; the seal requires zero identity residuals.
No floating-point tolerance or unverified rational reconstruction is used.

All four validation modes agree. Full payload:
 ea56d425d4f0033aad9870cb9494925903adc175d7f77d05bac063f86a5ce5fa.
Normal2.242657s,replay2.260571s,memcheck111.197685s,synccheck3.545232s.
The long sanitizer stage is validation overhead, not the ordinary runtime.
The GPU was observed at100% utilization and353.54W during the full sweep.
Host work consists of compilation, IO, orchestration and hashing.

Pilot payload:
 51d4c91ddee583523298f77a5c6e81f95a3f826fa0fbc5e5f6b0d48ce03ae514.
Independent Grassmann audit payload:
 1c2289cb4b8b8bc28980659e8e5467767f27c91d6e3b9e4fa9c2453697b4e113.
The pilot and full sweep completed before the separate differentiation
audit finished; all three are required together before this promotion.

## Remaining boundary

The epsilon psi^5 variation is still unchecked. Matching the known action
and these Noether sectors does not automatically prove that last sector,
the full nonlinear supersymmetry algebra, auxiliary-field completion,
physical real-structure conventions, or scalar-U irreducibility.
