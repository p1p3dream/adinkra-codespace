# Scalar curvature descent over the mass-shell cone

Follow-up: `adynkra-11d-scalar-gauge-saturation-presentation-20260912.md`
gives explicit polynomial gauge-image generators, a finite saturation bound,
and a constrained-parameter realization of the full kernel. The missing
free-generator and ambient-extension boundaries below remain applicable.

September 12, 2026. This consolidates the existing exact certificates into an
algebraic module construction. It is not a new dense matrix replay.

## 1. Statement and precise category

Work over k of characteristic zero with the pinned gamma representation,
or its complexification. Let

```
R=k[p_0,...,p_10]/(p^2), X=Spec(R) minus the origin,
U=A, E=im(slash(p)), J=(Q(E)), C=Ann_U(J^15).
```

U is the scalar superfield in its polynomial cyclic regular-module basis.
The preceding saturation proof gives `C=(J^2 :_U m^166)`.

The existing polynomial seed and curvature supercharges determine:

1. An algebraic A-linear surjection on X from `J^2/J^3` to the physical
   curvature bundle P, of rank `128|128`.
2. A unique R-linear curvature-valued map `F_C:C -> R^5115` extending that
   comparison through `C|_X=J^2|_X`. Its image is supersymmetry-invariant,
   and F_C intertwines the constrained supersymmetry action with the
   polynomial curvature action.
3. An explicit formula on redundant radical-pair parameters, and finite
   denominator-cleared formulas on C, described below.

Surjectivity is asserted over X. No assertion about the rank of a tensor
fibre at the singular origin is made. No ambient polynomial matrix on U,
complete free gauge presentation, or off-shell formulation follows.

## 2. Physical curvature bundle, not zero-curvature cohomology

Let V be the free module of the 583 component potentials. Its gauge map
is `K: R^98 -> V`; its curvature map is `F_comp:V -> R^5115`. Let Euler
be the linearized Einstein, three-form, and Rarita-Schwinger equations.
On X define

```
P = F_comp(ker Euler),
P isomorphic to (ker Euler)/(im K).
```

The second statement uses `ker F_comp=im K` at nonzero momentum. It can
also be seen directly without an Euler rank assumption. Pick v with
p(v)=1. Vanishing p-wedge-A and p-wedge-psi implies respectively
`A=p wedge i_v A` and `psi=p i_v psi`. If the double curl of h vanishes,
contracting both curl pairs with v gives

```
h_ab=p_a h_vb+p_b h_av-p_a p_b h_vv.
```

This is a metric gauge variation with `xi_a=h_av-p_a h_vv/2`.
These are chart identities, not a division by p squared.

The pinned physical representatives, their independence modulo gauge,
and the historical component Euler/gauge dimensions give rank `44+84|128`
at p=(1,1,0,...,0). All maps are Lorentz-covariant polynomial tensor maps.
Over the complex numbers, the nonzero null cone is a single Spin orbit:
extend any nonzero isotropic vector to a hyperbolic pair, match the
nondegenerate orthogonal complements, adjust determinant, and lift to Spin.
Thus the ranks are constant on X and the displayed image and quotient
are vector bundles. The rational construction descends to the original
coefficient field; complexification is only used to establish rank and
identity statements by faithful field extension.

This does NOT define the physical states by setting curvatures to zero.
The physical curvature bundle is the image of Euler solutions.

## 3. Bind the polynomial supercharge action to P

The component laws used here are precisely those in the polynomial
curvature-chain proof, including the flux contraction coefficient 3 and
the cleared fermionic denominator 6. That suite proves

```
Q_curv F_comp = F_comp Q_field
```

as a full polynomial identity at arbitrary momentum. The earlier
null quotient joins check both directions of every one of the 32
supercharges against the complete physical representative spaces.
Consequently Q_field preserves Euler solutions modulo gauge at the
pinned point. The same property holds at every nonzero null momentum
by covariance and the orbit argument. Hence Q_curv preserves P.

All 528 charge anticommutators on the pinned physical space satisfy the
Clifford relations. Covariance extends them to P over X. The radical
charges annihilate P: this is checked on the entire pinned module and
then transported in the same manner. Thus P is an A/J-module bundle.
These facts do not assert closure of Q_curv on all 5115 unconstrained
curvature entries.

Fibrewise the active sixteen-generator Clifford algebra acts as
`Mat_256(k)` after complexification. Its action on P is the full
endomorphism algebra. Therefore P's fibres are irreducible active
Clifford modules. This is neither simplicity as an arbitrary R-module
nor irreducibility of the intact scalar superfield.

## 4. Intrinsic algebraic comparison without choosing Lorentz frames

On X, E is a rank-sixteen subbundle and J is its nilpotent radical ideal.
The PBW filtration gives a canonical bundle isomorphism

```
J^2/J^3 = (A/J) tensor Lambda^2 E.
```

Changing an active lift by an element of E changes a product with two
radical factors only by J^3, so no complement choice enters this map.

The tensor

```
m(v wedge w)_abcd = v^T C Gamma_abcd w
```

is a polynomial bundle morphism from Lambda^2 E to P, supported in the
four-form curvature sector. To check its physical image, use the
polynomial generators v=N e_alpha, w=N e_beta. The seed certificate
proves closedness and co-closedness, with potential `2 i_p H_4`; the
complete sandwich identity binds these expressions to the pinned gamma
basis. Alternatively, the closed/co-closed pinned image and covariance
prove the same bundle containment. The latter is not a claim that the
finite momentum samples alone exhaust all polynomial identities.

Define intrinsically

```
P_2(a tensor t) = Q_curv(a) m(t).
```

Since J annihilates P, the formula is independent of the representative
of a in A/J. Every ingredient is an algebraic bundle morphism, making
P_2 regular on X before any Hartogs argument is invoked. At the pinned
point it is the certified fixed-fibre comparison, with the bound seed
sign and curvature identification. Its rank is 256 there and therefore
everywhere on X. This proves the first part of the statement.

In particular, existence here does not rest on a collection of unrelated
fibre maps or on an unproved globally regular choice of Lorentz frames.

## 5. Polynomial descent on the radical-pair image

Use the finite redundant presentation

```
d_0: A tensor Lambda^2(k^32) -> J^2,
d_0(a tensor e_alpha wedge e_beta)=a D_alpha D_beta.
```

On its free parameter source, define

```
f_0(a tensor e_alpha wedge e_beta)
    =Q_curv(a) [(N e_alpha)^T C Gamma_4 (N e_beta)].
```

Here Q_curv(a) means evaluation of the ordered PBW word for a. No claim
is made that these matrices represent A on the whole ambient curvature
space; they do represent A on the physical seed and its orbit. Thus
this definition is polynomial and is compatible with A multiplication
where it is being used.

If d_0(z)=0, then f_0(z) vanishes on X by the intrinsic comparison in
section 4. Each component of f_0(z) is an element of the domain R, so
it vanishes globally. Hence f_0 factors uniquely through a polynomial
module map on J^2. This establishes relation compatibility for the
entire redundant parameter module, not just a finite list of tested
basis vectors or supercharge word lengths.

## 6. Extension to C and effective relative formulas

R is a hypersurface, hence Cohen-Macaulay, and its singular locus is
only the origin, of codimension ten. It is therefore normal by the
[Serre criterion](https://stacks.math.columbia.edu/tag/033P).
Regular scalar functions on X extend uniquely across the origin; this
follows from the height-one intersection description of a normal domain,
as in the [algebraic Hartogs remark](https://stacks.math.columbia.edu/tag/0BCS).

For u in C, its comparison on X has 5115 regular scalar coordinates.
Extend each coordinate to R and call the resulting vector F_C(u).
Uniqueness gives R-linearity and agreement with the map on J^2.
Intertwining holds on X by construction and therefore globally by
polynomial torsion-freeness. The same argument proves uniqueness of F_C.

There is also a finite relative operator formula, not just an existence
statement. For each of the eleven null charts in the saturation proof,
let

```
W_ij(u)=ell^16 C_j C_i f(H)u.
```

These are polynomial operators U -> U because all denominators have
been cleared. Let tau:U -> A be the polynomial inverse of the cyclic
PBW identification. Set

```
T_ell(u)=sum_(i<j) Q_curv(tau(W_ij(u))) m_ij.
```

This is a finitely specified polynomial matrix on U, although its full
rank-2^32 input expansion has not been materialized. On C it satisfies

```
T_ell(u)=ell^16 F_C(u).
```

Thus the eleven quotient formulas agree on overlaps and define regular
outputs on C. The homotopy proves the finite numerator prescription;
Hartogs proves extension of these outputs. This does not assert that
each ambient matrix entry T_ell is divisible by ell^16 before imposing
the source constraints. That stronger assertion would give an ambient
extension and has not been proved.

## 7. Gauge kernel: what is explicit and what is still missing

Over X the fixed-fibre section of P_2 is equivariant under the null
little group. Spin(9) covariance is checked; null rotations act trivially
on E, A/J, and physical curvatures. Thus it transports algebraically as
an associated-bundle section L_2, with

```
P_2 L_2=I, ker P_2=im(I-L_2 P_2).
```

This is a layer section, not a section into the original scalar source.
The intrinsic definition in section 4 establishes descent without relying
on this transport argument. Its role here is to describe the layer gauge
image. In J^2 the gauge subbundle is the inverse image of that kernel,
and includes J^3.

Globally the kernel can now be specified by polynomial equations rather
than an undefined comparison: `u in C` and `T_ell(u)=0`, for any one of
the chosen nonzero ell, suffice. Torsion-freeness and
`T_ell=ell^16 F_C` prove this assertion. This is an equation presentation,
not yet a generator presentation of gauge transformations.

For `G_0=J^2 intersect ker F_C`, the proven finite relation is

```
ker F_C = (G_0 :_U m^166).
```

Missing: explicit polynomial generators of G_0, the required saturation
relations, and any requested free gauge-for-gauge resolution. Neither a
kernel equation nor finite generation by Noetherianity replaces these.

## 8. A non-splitting fact that limits the irreducibility claim

At every nonzero null fibre, any A-linear map from the physical module P
into C has image annihilated by J, because J annihilates P. But in the
regular scalar algebra

```
Ann_U(J)=J^16 subset J^3.
```

To see this, expand in radical exterior monomials. Every term of degree
less than sixteen is detected by multiplying with a missing generator;
only the top radical exterior degree is annihilated by all generators.
The same annihilator inside C is J^16.

Our comparison kills J^3. Consequently its composition with ANY A-linear
map P -> C is zero. There is no supersymmetry-equivariant section of
`F_C:C -> P` on even one nonzero null fibre. In particular, L_2 cannot
be lifted to such a section into C.

This is an irreducible quotient of a nonsplit constrained scalar source,
not a direct summand of that source. It explains exactly why the layer
projector is not a decomposition certificate for U. It also means that
searching indefinitely for a lifted projector for this particular quotient
would be the wrong next computation.

## Evidence bindings

Use the current 23-suite index and its per-suite retrieval audits:

- physical_null_graviton_arrow_v1: representatives and Euler/gauge binding;
- physical_null_susy_closure_v1: all physical charges and anticommutators;
- null_offshell_closure_defect_v1: full physical-to-quotient joins;
- physical_spin9_covariance_v1: covariance and null-rotation spin action;
- scalar_null_subquotient_v1: layer comparison, radical action, seed binding;
- scalar_null_covariant_seed_v1: polynomial seed identity;
- physical_curvature_chain_map_v1: the arbitrary-momentum chain map;
- scalar_source_saturation_homotopy_v1: finite relative denominator bound.

Sanitizer scopes remain exactly those in the receipts. This proof does
not upgrade scoped racechecks to full racechecks, rerun historical Euler
ranks, or establish the unresolved off-shell superfield decomposition.
