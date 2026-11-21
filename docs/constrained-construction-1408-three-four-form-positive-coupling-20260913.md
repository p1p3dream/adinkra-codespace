# A lower 1408 fermion admits genuine three-/four-form auxiliary injections

September 13, 2026. Positive physical-sector compatibility, not closure.

**Next-gate outcome:** adding the scalar gives a fixed 496 seed, but its
seven degree-one curl channels cannot factor the pinned old FF defect.
See `constrained-construction-curl496-negative-result-20260913.md`.
The bosonic compatibility identities below remain valid.

## What changed

Additional ordinary spinors admitted only Gamma_a S injections. A new
lower gamma-traceless two-form-spinor chi_ab of dimension 1408 instead
admits nonzero L2 contributions on both a three-form and a four-form.
These are outside the common Gamma_a S image of the previous obstruction.

This is a change to the physical three-form transformation law. It is not
the previously discarded copy/Z doubling or a parametrization of known
on-shell data. No invariant splitting or full irreducibility claim is made.

## Exact positive couplings

Let chi have engineering dimension 1/2 and let X3,X4 have dimension one.
Use

```
D_alpha(chi)_abc = bar(e_alpha)(Gamma_a chi_bc
                             +Gamma_b chi_ca+Gamma_c chi_ab),
D_alpha(chi)_h = 0.
```

For p=3,4 define T_beta(X)_ab=X_abI Gamma^I e_beta, with ordered remaining
indices I, and E90_p=90 P1408 T_beta. The exact full-potential identities are

```
S(D,E90_3) = 6 S(b,L1_3) + 5 S(b,L2_3),
S(D,E90_4) = -33 S(b,L1_4) + 75 S(b,L2_4).
```

Consequently choose the fixed injection columns

```
l3 = 6 L1_3 + 5 L2_3,       E3 = -E90_3,
l4 = 33 L1_4 - 75 L2_4,     E4 = +E90_4.
```

Then S(b,l)+S(D,E)=0 on every original bosonic potential, for both
independent auxiliary inputs. One chi field may receive E3(X3)+E4(X4);
no extra copy of chi is needed merely to state this compatibility identity.
Source-map multiplicities and simultaneous source compatibility are still
separate obligations.

The factor 90 is explicit. Dropping it from E3/E4 while retaining these
integer l coefficients would change the identity.

## Projector prerequisites and full checks

The reused projector is

```
P(T)_ab = T_ab-(Gamma_a t_b-Gamma_b t_a)/9+Gamma_ab s/90,
t_b=Gamma^a T_ab, s=Gamma^b t_b.
```

Before the compatibility test the device verifies

```
(90P)^2=90(90P),  Gamma^a P(T)_ab=0,  trace(90P)=126720.
```

The formula is the identity on every gamma-traceless T. Hence its image
is exactly the full rank-1408 gamma-traceless space. The actual E90 maps
are built from this projector, and their gamma trace is also zero.
All signed-permutation support checks pass.

At both p=3 and p=4 the three-column coefficient matrix has exact rank two
and a one-dimensional kernel. Exported integer kernel vectors in column
order (bL1,bL2,D E90) are

```
p3: (144,120,-24),
p4: (792,-1800,24).
```

The rank lower certificates are the independently bound form minors.
Exhaustive kernel checks cover 39029760 entries for p3 and 78059520 for p4.
Independent dense product checks cover 4096 entries per column, including
all 1760 ambient two-form-spinor coordinates in the new D E products.
This is not a sample-based rank upper bound or a momentum slice identity.

## Remaining block equations

Write X=X3+X4, with fixed b,D,l,E above. The current architecture has
transformation matrices

```
Q_(bosons <- fermions) = [ b  D ],
                         [ m  n ]

Q_(fermions <- bosons) = [ f  l ],
                         [ s  E ]
```

where rows/columns are (B0,X | psi,chi). The unknown m,n,s have derivative
degree one. Only the B0 <- X anticommutator block has been solved.
The remaining equations, with w=2B_alpha,beta(p), are

```
BB:     S(b,f)+S(D,s)-w I_B,
XB:     S(m,f)+S(n,s),
XX:     S(m,l)+S(n,E)-w I_X,
psi psi: S(f,b)+S(l,m)-w I_psi,
psi chi: S(f,D)+S(l,n),
chi psi: S(s,b)+S(E,m),
chi chi: S(s,D)+S(E,n)-w I_chi.
```

The original gauge remainders must be handled in these equations; they
have not been suppressed by imposing Euler equations. A next useful gate
is whether the fixed l3,l4 image can factor the old psi-psi defect through
admissible degree-one m maps. Passing that gate would still leave the
other listed blocks.

At a timelike old gauge quotient this provisional field list has
670 bosonic and 1728 fermionic coordinates. It cannot be a complete
32-supercharge off-shell module. Further fields or a changed architecture
remain necessary; the point of this gate is a concrete coupling outside
the previously excluded ordinary-spinor class.

## Source and freeness scope

The scalar inventory motivates the bare theta18 three-/four-form channels
and the theta17 lower 1408. The separate source highest-vector work does
not yet identify these target tensors with actual scalar components under
a common supercharge map. That join is still required.

The identity here is strict on arbitrary abstract auxiliary inputs, so it
is sufficient on any source image. Conversely, earlier exclusions from
strict compatibility require independent/free auxiliary inputs over
R=k[p]; they must not be silently applied to nonfree derivative images.
This positive result does not establish auxiliary elimination or an
ordinary-scalar irreducible subquotient.

## Receipt

Both-host seal:
`results/constrained_construction_boson_tensor1408_v1/sealed_report.json`

SHA256:
`5bf5b23a615ccb49a178eafa91d246b4aa3dfad9a68a8672f4f8b37d29273ca5`

Modes: normal 0.496s, memcheck 4.304s, synccheck 0.668s, replay 0.451s.
All four reports and payloads agree. All 28 input/artifact bindings were
verified after retrieval. The sealed projector result is
(0,0,0,0,0,0,0,126720), with every failure counter zero.
