# Finite presentation prerequisite for the global superspin origin gate

September 13, 2026. This inventory distinguishes the actual source-image
carrier from an older scalar-curvature gauge presentation. It produces a
machine-readable block manifest, but no relation matrix and no GPU launch.

## 1. Exact carrier and grading

Use

    T=Q[p_0,...,p_10],       s=p^2,       A=T/(s),
    U_T=the ordinary scalar cyclic module, rank_T(U_T)=2^32,
    C_sigma=ker M_sigma intersect ker N_old,
    I_sigma=Fhat120(C_sigma) inside U_T,
    N_sigma=I_sigma/s I_sigma,            sigma in {plus,minus}.

The global selector's carrier is `N_sigma`, often abbreviated `M_C` in the
selector notes. It is not `im(Fhat120 mod s)`. Image formation need not
commute with reduction modulo `s`; retaining the intrinsic quotient
`I_sigma/s I_sigma` is the point of the earlier DVR/Tor distinction.

The two branches must remain separate. The existing generic facts are

    rank U                                      4,294,967,296
    rank im M_sigma                                65,536
    rank im N_old                              88,080,384
    rank im(M_sigma,N_old)                     88,145,920
    rank C_sigma                            4,206,821,376
    rank I_sigma and N_sigma                    7,864,320
    rank ker(Fhat120|C_sigma)               4,198,957,056.

The first two constraint images are disjoint generically. The final image
rank is `65,536*120`. Since `I_sigma` is a submodule of free `U_T`,
multiplication by `s` is injective on it. At the height-one null prime its
intrinsic quotient has the same rank over `A`. These are generic ranks, not
origin fiber dimensions.

For homogeneous bookkeeping use the doubled engineering grading

    deg(p_a)=2,       deg(theta_I)=-|I|.

Then ordinary `D` and `Q` have degree one, and the sealed operator degrees
are

    deg M_sigma=30,   deg N_old=48,   deg Fhat120=32,
    deg slash=3,      deg Delta=2.

This grading makes both the derivative and `p theta` pieces homogeneous. A
plain momentum-degree table without the theta-basis shifts would split each
operator into several blocks and is not an adequate presentation manifest.

## 2. The exact graph block that exists before a presentation

The actual polynomial image over `T` has the finite graph-kernel description

    Gamma_sigma=ker A_sigma,

with

    A_sigma = [ M_sigma    0
                N_old      0
                Fhat120   -I ] : (U_T)_x plus (U_T)_y -> U_T^3.

In the graded version, shift the `y` copy by 32 and shift the three target
copies by 30, 48, and 32 respectively. The displayed `-I` then has the same
degree as `Fhat120`; it is not an inhomogeneous shortcut.

Projection to `y` gives `I_sigma`, and its kernel is
`ker(Fhat120|C_sigma)`. In raw `T` ranks the block has

    domain  2*2^32 = 8,589,934,592,
    codomain 3*2^32 =12,884,901,888.

This is an exact factorized definition, not a free presentation. To obtain

    F_1 --R_I--> F_0 -> I_sigma -> 0,

one must compute generators of `ker A_sigma`, generators of the projection
kernel, and relations among the projected generators. Generic ranks do not
supply any of those matrices.

After this `T`-presentation exists, tensor it with `A` to present
`N_sigma=I_sigma/sI_sigma`. Do not instead reduce the defining graph first:
that would present the pointwise image and discard the specialization Tor
kernel. The selector relation matrix below is `R_N=R_I tensor_T A`.

The block must stay factored by PBW mask, momentum degree, parity, and
Spin(11) type. A dense graph matrix is forbidden. Even the selector target
has generic rank

    197*7,864,320 = 1,549,271,040.

## 3. What the 9,920 generators actually present

The 9,920 count belongs to a different construction. There the source is

    C_old=Ann_U(J^15)=(J^2 :_U m^152)

and the map is the older physical curvature comparison `F_C`. The explicit
unsaturated gauge submodule is

    H=sum_(ten charts) H_n,
    ker F_C=(H :_U m^652).

Its generator parameter space over the source Clifford algebra `S` is

    S tensor [direct_sum_(n=1)^10 Lambda^2(Q^32)
              direct_sum Lambda^3(Q^32)].

Thus it contains

    ten chart pair corrections: 10*496 = 4,960,
    common radical triples:                4,960,
    total S-generators:                    9,920.

As an `R`-free source before relations this has rank

    9,920*2^32 = 42,606,075,576,320.

The pair correction has leading momentum coefficient degree 20 and combined
doubled engineering degree 42. The common radical triple has leading
momentum coefficient degree 3 and combined doubled engineering degree 9.
The complete pair correction contains several PBW lengths, so its ordinary
momentum coefficient degree alone is not a homogeneous module grading.

These formulas give a factored generator map `K_H:S^9920->U`. They do not
give `ker K_H`. The colon equality gives membership and a stopping exponent;
it does not output generators of the saturation, relations among the 9,920
columns, or a Castelnuovo-Mumford regularity bound.

More importantly, no sealed theorem identifies

    C_old with C_sigma,
    F_C with Fhat120,
    H with ker(Fhat120|C_sigma),

or the saturated old gauge quotient with `N_sigma`. Therefore exactly zero
rows of a relation matrix `R_N` for `N_sigma` may be imported from the 9,920 family.
Doing so would change both the carrier and the map.

The constrained-parameter construction does not repair this mismatch. With
ten chart variables it starts from

    U plus direct_sum_(n=1)^10 S^(496+4960),

whose raw `R` rank is `234,337,710,637,056`, and imposes ten equations
`ell_n^66 u=K_n z_n`. It presents parameters whose image is the old gauge
kernel, not first syzygies of the actual `N_sigma`. Relations among the `K_n`
parameters are still absent.

## 4. Existing artifacts and exact boundaries

The relevant immutable inputs are:

| Artifact | SHA256 | What it supplies |
| --- | --- | --- |
| `results/constrained_construction_global_superspin_selector_v2/sealed_report.json` | `52446bb472fc9133a3401f51ae0d007e90de50a8dd6239059fde21d65d94e33a` | 32 slash plus 165 Delta equations on the punctured cone; no origin presentation |
| `results/smaller_graviton_two_constraints_v1/sealed_report.json` | `ad555d0c2c5cd212ac8d52f57ad95a82abb58ab30bedf33982aa77b575d67b78` | definitions, degrees, generic ranks of `M_sigma,N_old`; full `B(D,p)` tensor table explicitly not expanded |
| `results/scalar_120_mass_shell_factor_v1/sealed_report.json` | `968723c397bdc85e76aa4ae4738aebd272da741287d5d33f579aff8025e033eb` | factorized `Fhat120`, degree 32, and `Fhat120^2=c(p^2)^8Fhat120` |
| `results/constrained_construction_physical_socle_actual_c_v1/sealed_report.json` | `5423aabebccc62df63dd92151f292c7b836b562c7ea0c2526c11ca94e13e3a98` | physical submodule in both actual branches; no whole image-lattice equality |
| `results/scalar_source_saturation_homotopy_v1/report.json` | `6ce7c12b929dfd0598a52a3b0e4c1792c2f68e0b5d828b6a6436966374fb2335` | old-source chart homotopy and the refined source exponent 152 after the monic-quadric argument |
| `results/scalar_source_gauge_dual_v1/report.json` | `b61331d0f9fa804622b56198cea7a5629cf14a8b9755e654c4d6b46545acb343` | old `F_C` pair-correction formula; no generator or relation expansion |
| `docs/adynkra-11d-quadric-saturation-refinement-20260912.md` | `2f86ba5dc46414d86c05cd1230723cc5b8279abd73ce97d69658fb934f9ae8fc` | ten-chart exponents 152 and 652 and the 9,920 count |

The normalized intertwiner defining `B(D,p)` is mathematically unique, but
its global coefficient tensor is not an artifact. Fixed-momentum spectrum
payloads cannot be treated as its polynomial coefficient matrix.

## 5. The 197 required presentation lifts

After `R_N` exists, each selector component needs an actual chain lift.
For the 32 odd slash components

    L_alpha=sum_i H(p)_alpha^i Q_i,        degree 3,

export an odd matrix `D^L_alpha:F_0->F_0` and an odd relation homotopy
`H^L_alpha:F_1->F_1` such that

    D^L_alpha R_N=R_N H^L_alpha.

For every `0<=a<b<c<11`, export the 165 even degree-two matrices

    D^Delta_abc:F_0->F_0,
    H^Delta_abc:F_1->F_1,
    D^Delta_abc R_N=R_N H^Delta_abc.

All 197 identities must hold coefficientwise over `R` and separately for the
plus and minus branches. They must preserve parity, internal shifts, the
mass-shell relation, and the source-image relations. For the subsequent
`Tor_1` gate, extend each lift one more step to `F_2` and verify the chain
identities there. A commutator identity on a generic fiber does not replace
these relation homotopies.

The source algebra gives useful discovery identities:

    [Fhat120,Q_i]=0,
    Q_i C_sigma subset C_sigma,
    J_ab C_sigma subset C_sigma,
    12[Delta_abc,Q]=H(p)^T Gamma_abc Q.

They show what the lifts must represent, but cannot define matrices on
unknown generators or unknown relations.

## 6. Smallest constructible next artifact and its blocker

Do not begin with `R_N`. The next mathematical primitive is the normalized
intertwiner

    Sym^4_0(Q^11) -> Lambda^8(Q^32).

Its source has dimension `1001-66=935`, while the target ambient exterior
space has dimension

    binomial(32,8)=10,518,300.

A raw dense coefficient tensor against all 1,001 quartic monomials would
have `10,528,818,300` entries, or 78.45 GiB as signed 64-bit integers. A
dense 935-vector target basis would still have `9,834,610,500` entries. The
only acceptable construction is a sparse weight-block export plus a
`935 by 935` compressed intertwiner, which has 874,225 possible entries and
occupies only 6.51 MiB densely in signed 64-bit form.

The current artifacts do not yet bind its source convention. Both
`graviton_repair_target_seeds_v1` and `momentum_quartic_scalar_seed_v1`
explicitly report `source_intertwiners_joined=false`. The latter certifies
one target zero-weight vector obtained along one lowering route, with
`max_abs=90`, `max_raw=720`, 60,408 short-root checks, 323,520 positive-root
checks, and 36 mutation terms. Those numbers are not a coefficient bound or
path-agreement proof for all 935 source vectors. The repaired regular cyclic
source variance also has not been joined to that historical seed producer.

Therefore the global `B(D,p)` tensor export was not implemented. Its smallest
authorized precursor is a `935 by 935` source-target representation join:

1. export the canonical harmonic-quartic source basis and all five B5
   Chevalley lowering matrices in the pinned vector basis;
2. export the generated 935-dimensional target submodule in the corrected
   source-D convention, using sparse `Lambda^8` weight blocks;
3. solve the compressed intertwiner with the fixed
   `STF(e^4) -> SCALP4S1` normalization;
4. verify every five-generator Chevalley intertwining equation, every
   repeated-weight lowering-path agreement, tracefreeness of all 1,001 raw
   quartic columns, and the reference seed;
5. derive a global coefficient bound before choosing signed 64-bit or
   wider arithmetic. The existing bounds 90 and 720 apply only to the one
   scalar seed and may not be extrapolated;
6. require mutations that flip one source short-root sign, delete one target
   lowering contribution, alter the trace subtraction, and change the
   reference normalization.

This precursor is GPU-first and needs no dense ambient allocation. Each
weight block can be constructed, compared, emitted sparsely, and released.
Only after it passes may the complete sparse quartic coefficient tensor be
exported and the factorized graph block `A_sigma` be considered complete.

The first genuine presentation calculation is then a sparse blockwise kernel
of `A_sigma` over `T`, followed by projection-kernel syzygies and reduction
to `A`. A GPU launch for that phase still requires an exact terminal degree
or regularity bound and a memory manifest. Neither is currently available.

The old `K_H:S^9920->U` seed-column map could also be expanded GPU-first from
existing formulas, but it is not a prerequisite for `N_sigma` and would not
produce any `R_N` relation. Launching it now would be irrelevant work.

## 7. Current decision

The machine-readable manifest is
`results/constrained_construction_global_superspin_origin_presentation_manifest_v1/analytic_manifest.json`.
It records all exact ranks, degrees, generator counts, and missing maps.
No finite `F_1->F_0` presentation of `N_sigma` exists in current artifacts. The
9,920 formulas provide no reusable relation rows for it. No GPU job was
launched.
