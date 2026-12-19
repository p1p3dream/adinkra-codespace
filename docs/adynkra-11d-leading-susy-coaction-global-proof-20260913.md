# Leading supersymmetry coaction: global rational comparison

## Result and conventions

At p=0, in the fixed physical Clifford and component conventions, the
leading gravitino source and both leading bosonic sources obey

    partial_parameter Phi_psi - Phi_B BF_parameter = k L_parameter mod I.

Here k=lambda partial_theta, I is the eleven-generator pure-spinor ideal,
and BF is the actual saved component supercharge block. This is the leading
fermion-input component of the coaction comparison, not every component or
momentum order. The qC=-S q convention gives this sign on the field block.
No printed field phase or raw component coefficient was changed.

The device directly differentiated the already globally proved representative
U_shape, rather than assuming separate field-shape fits imply equivariance.
With Hcol=4 Phi_h BF_h and Acol=Phi_A BF_A it obtained

    16 partial_parameter U_shape = k(sum g_j G_j) + 15 Hcol + 60 Acol mod I.

Both extra physical channels, the independent trace column and Gamma^4
three-form column, have coefficient zero. The 78 exact rational gauge
coefficients and original graph identifiers are in rational_witness.json.
Combining Phi_psi=(4/15)U_shape+k Lambda_psi mod I with
{partial_parameter,k}=0 gives the explicit composed polynomial homotopy

    L_parameter = sum g_j G_j/60 - partial_parameter Lambda_psi.

The prior Lambda_psi is the gauge witness in the bound global leading-source
comparison, with denominator 105. Derivatives preserve I. This certificate
exports a gauge witness modulo I, not explicit coefficients of its eleven
ideal generators. It uses no inverse momentum or spinor coordinate.

## Complete closed-space certificate

The independently counted closed equivariant target has dimension 82,
including a gauge image of dimension 78 and four bosonic homology channels.
The corrected basis has 78 actual k images and four closed bosonic columns.
It evaluates at lambda=e_0+i e_2, where all eleven quadrics vanish exactly
as Gaussian integers. Real and imaginary parts are rational measurements.
An 82-by-82 measurement minor has determinant 33934 modulo 65521; both
inverse products pass all 13448 checks. Thus its rational determinant is
nonzero and these columns form a complete basis of the closed quotient.
No pure-spinor orbit-density or ideal-radical assertion is used.

The differentiated U_shape is closed because its prior global identity
shows k U_shape=0 mod I and theta differentiation anticommutes with k.
Consequently it belongs to this finite closed space. Equality on the
injective 82-row rational measurement map proves a global quotient identity,
not just agreement at a favorable spinor point.

The 82-by-83 augmented matrix has rank 82 at three solve primes. Rational
reconstruction gives the displayed coefficients. Multiplying a residual by
all solution denominators gives an integer bounded in magnitude by 2^401.
Twenty-seven distinct verified primes above 2^15, coprime to every
denominator, have product greater than 2^405. All 2214 row-prime residuals
vanish. This proves exact rational equality, independently of reconstruction
heuristics. All 4096 additional realified rows agree modulo 65521; these
are diagnostic checks, not the completeness argument.

## Independent derivative and failure history

Two derivative implementations agree on all 4096 integer entries. One
inserts the parameter into the sorted exterior coefficient and expands
24 permutations. The other uses the four product-rule slots and six
permutations of the remaining theta variables. Duplicate-variable cases
are included. Changing an actual augmented-matrix RHS entry is detected.

The first basis attempt is retained, not overwritten. It found only 77
gauge directions and 81 closed columns, so it was not a complete witness.
Its sampling correlated a support bias with complex parity. The corrected
version broadens the sample strata and chooses that parity independently.
It also removes an erroneous extra eta(mu) in the auxiliary Gamma^4 column:
for covariant input psi_mu, Gamma_{abc}{}^mu carries eta(a)eta(b)eta(c)
in this upper-gamma representation, not another eta(mu). Gauge rank improved
independently of that fourth-column correction because gauge columns precede
all physical columns. The failed run reported no memory errors but failed
the mathematical rank gate. No claim of a physical obstruction was made.

## Validation and scope

Corrected basis: 2031 graphs, 2048 complex samples, gauge/closed ranks 78/82,
zero tail and minor residuals. Memcheck 99.708674s, synccheck 2.583262s,
normal 2.424931s, replay 2.432367s. Identical payload:
bc5f909ee529b5ad02657357bfad0ea26c4e2a2b50ddc2fee9076f8a5af80e4f.

Solve: memcheck 0.329414s, synccheck 0.333838s, normal 0.245763s,
replay 0.231105s. Identical payload:
b06c71e8ef286caa0cbdd7f2ff652ac60fa652079c580e31300a6cd5d04f1826.
Scientific coefficient, derivative, rank, CRT and residual arithmetic runs
on the GPU. Host compilation, orchestration, IO, hashing and binary decoding
remain. Small solves do not require or achieve sustained GPU saturation.

Some inherited runner descriptive metadata names an older diagnostic; the
bound producer, input hashes, stage results and explicit seal predicates
identify this calculation. The solve's generic passed flag alone would not
certify normalization. This receipt separately requires the exact physical
coefficients [15,0,60,0] and leading_component_normalization_verified=true.

This is an actual leading 11D generator-level coaction witness. It is not a
full published-index/field-phase translation, momentum-dependent or all-arity
equivariance, an off-shell formulation, or an irreducibility theorem.
