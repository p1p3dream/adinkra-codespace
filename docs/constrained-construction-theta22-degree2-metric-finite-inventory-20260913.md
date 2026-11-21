# Finite degree-two theta22 metric-source gate

This bounds one insertion problem: polynomial momentum degree exactly two,
linear in a tracefree metric tensor h, with values in the ordinary scalar's
literal theta22 coefficient space. It is not an inventory of all source
families, derivative degrees, constraints, or supergravity formulations.
No new numerical calculation or 935 run is authorized by this note.

## 1. Complete tensor-product calculation

Let V be the eleven-dimensional vector representation and H=Sym^2_0 V,
dimension65. A homogeneous quadratic momentum insertion is an intertwiner

    Sym^2 V tensor H -> Lambda^22 S.

The invariant volume identifies the target with the dual of Lambda^10 S;
these tensor irreducibles are self-dual, so the bound theta10 inventory
counts the insertion channels too. The actual source convention still uses
the pinned Phi=H_top alpha map, not a raw coefficient transpose.

The ordinary GL decomposition is

    [2] tensor [2] = [4] + [3,1] + [2,2].

Taking orthogonal traces gives

    [4]   = [4]_0 + [2]_0 + [0],
    [3,1] = [3,1]_0 + [2]_0 + [1,1],
    [2,2] = [2,2]_0 + [2]_0 + [0].

The tracefree dimensions are935,2025,1144 respectively. In particular
[3,1]_0 has B5 Dynkin label21000, not the larger31000 hook previously used.
For an independent dimension check, the GL dimensions are1001,2145,1210;
subtracting their trace dimensions66,120,66 gives935,2025,1144.
Removing the scalar in the second input Sym^2 V yields

    Sym^2 V tensor H = 1 + 55 + 2*65 + 935 + 1144 + 2025.

Equivalently Sym^2(H)=1+65+935+1144 and Lambda^2(H)=55+2025.
This is a decomposition of actual representation spaces, not only a
comparison of their total dimensions.

## 2. Exactly three insertion channels, exactly two on the screen

The bound theta10 fixture contains each of00000,40000,02000 exactly once,
and none of01000,20000,21000. Therefore the intertwiner space above has
exact dimension three. Representative channels are

1. The scalar p^a p^b h_ab times the unique exterior invariant.
2. The935 component STF(p tensor p tensor h), followed by its unique embedding.
3. The1144 component W_lin(p,h), followed by its unique embedding.

At the fixed null screen graviton, tr(h)=0 and p^a h_ab=0, so the scalar
channel vanishes. The remaining two channels are independent and nonzero
before the image observation: at p=v1,h=v2^2, their source tensors include
respectively the tracefree symmetric v1^2 v2^2 and the pure Weyl
(v1 wedge v2)^2.

Thus the scalar-unit observation on this fixed screen insertion space is
a linear functional on a two-dimensional space. Test the Weyl channel first.
If it has nonzero unit projection, this gate succeeds without a935 test.
If it vanishes, one935 test exhausts the remaining screen possibility.
If both complete scalar-unit projections vanish, every linear combination
in this fixed screen/degree-two/theta22 category vanishes under that
observation. No further families inside this same category need scanning.
This is not a no-go for another degree, theta level, changed field data,
or a different observation.

## 3. Actual source constructions and the gauge distinction

The bounded quartic receipt supplies a nonzero primitive1144 embedding in
Lambda^4 of the covariant D generators. Its exterior L^3/3! lift lies in the
unique Lambda^10 copy. This is the currently prioritized Weyl source.

The original GRAVSEE1 ID5 gives the935 at Lambda^8. Lambda^6 has no40000,
so the invariant symplectic contraction annihilates this copy: it is
primitive. Exterior L embeds it nontrivially into the unique Lambda^10
935. This identifies the fallback without constructing a new broad
Clebsch library. Its normalization and actual scalar-unit projection
would still need their own bounded joins if the fallback is reached.

W_lin(p,h) kills both metric-gauge tensors p_(a xi_b) and conformal-trace
tensors phi*g by the linearized Weyl identities. This is a curvature-type
insertion, not an inverse metric-potential map. Conformal trace is not
being declared an Einstein gauge symmetry.

STF(p^2 h) does NOT kill metric gauge. At h=p_(a xi_b), its symmetric
tracefree component is generally STF(p^3 xi), which is nonzero. A positive
935 screen-unit result therefore would not alone give a gauge-compatible
field map. It would require a separate F-image gauge Ward test. Neither
channel's raw source is automatically in C_sigma just because its scalar
projection is: the actual-C proof applies to the scalar-projected
preimage and specified endpoint channels, not arbitrary extra components.

With [h]=0,[p]=1,[theta]=-1/2, this insertion has [U]+11=2, hence [U]=-9.
That is insertion grading. It is not an extraction grading formula or a
claim that the old undressed theta16 normalization is unchanged.

## 4. Frozen local bindings

- `src/eleven_dimensional_prepotential.rs`, LOWER_LEVEL_FIXTURES levels6,8,10,
  SHA256 `d1878d7835c1bf683861a876d9c86adad482808f52cfed6e1c14514a4a400962`.
  This same source is bound by the quartic receipt below. Its level10
  multiplicities and absence checks are the explicit completeness premise.
- `results/constrained_construction_weyl_quartic_source_v1/sealed_report.json`,
  SHA256 `eb55d633ee0cd202b35ac7b0674024928e469540eb6cb596cd6ccec12e96ef03`.
  All eight input and sixteen artifact bindings were independently checked.
- `results/smaller_graviton_two_constraints_v1/sealed_report.json`,
  SHA256 `ad555d0c2c5cd212ac8d52f57ad95a82abb58ab30bedf33982aa77b575d67b78`.
  Its normalized935 construction is explained in
  `docs/adynkra-11d-smaller-graviton-two-constraint-proof-20260913.md`.

This note supplies a finite stopping rule for a precisely bounded insertion
space. It does not replace the ongoing exact scalar projection or promote
a representation count into a field-map or irreducibility certificate.
