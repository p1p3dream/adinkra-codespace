# Frozen lower two-form-spinor compatibility gate

September 13, 2026. A source-motivated change beyond ordinary spinors.

Use a new gamma-traceless two-form-spinor chi_ab, dimension 1408 and
engineering dimension 1/2. Its lower-boson map is the unique A3 channel

```
D_alpha(chi)_abc = bar(e_alpha)(Gamma_a chi_bc
                             +Gamma_b chi_ca+Gamma_c chi_ab).
```

There is no map to the STF metric; none is introduced. Test separately
one three-form and one four-form auxiliary input, both dimension one.
For each p=3,4 allow the existing two old-gravitino injections L1,L2 and
one new spinor injection

```
T_beta(X)_ab = sum_I X_abI Gamma^I e_beta, |I|=p-2,
E_beta(X) = P1408 T_beta(X).
```

All ordered components have the previously fixed normalization.

## Reused exact projector prerequisite

Recover the actual projector from scalar_gravitino_polynomial_lift.cu:

```
t_b=Gamma^a T_ab, s=Gamma^b t_b,
90P(T)_ab = 90T_ab-10(Gamma_a t_b-Gamma_b t_a)+Gamma_ab s.
```

The copied signed-permutation projector and check kernels are bound to
the original source by input hashes. Before the compatibility screen,
verify (90P)^2=90(90P), Gamma^a P(T)_ab=0 and trace(90P)=126720.
The same formula acts as identity on every gamma-traceless T, so this
establishes the complete rank-1408 projector, not a modular rank guess.

Build E90=90P T explicitly and also check its full gamma trace is zero.
No known on-shell parameter-space interpretation is being imported:
this is a new target-only lower fermion with independent source obligations.

## Exact equation and certificate

For p=3,4, classify the three columns

```
S(b,L1), S(b,L2), S(D,E90).
```

The third column uses E90, not E, so resulting coefficients must retain
that factor of 90 when written as physical couplings. Keep all 231 old
boson components and ordered charge pairs, with strict zero and no Euler
or timelike gauge quotient.

Use previously certified form-minor rows plus deterministic sample rows
to select exact integer minors. Reconstruct an integer kernel via Cramer's
rule and verify every entry of every relation. The full verification is
the upper-rank certificate; a sample never supplies that conclusion.
All entries must have magnitude at most 2048. With three columns,
determinants are bounded by 6*2048^3, and relation sums fit signed int64.
Independently evaluate 4096 dense products per column, including the full
1760 ambient two-form-spinor entries of D E90. Use the shared GPU lock
and all four execution modes with immutable input/artifact bindings.

## Scope

A nonzero surviving L2 coefficient would give a concrete compatible
injection outside the Gamma_a S class excluded for ordinary spinors.
It would not factor the old FF defect automatically, close the new
fermion or auxiliary blocks, or establish a common scalar-U embedding.
Bare theta18 form multiplicities and the new theta17/19 spinor source
work motivate these choices but are not target/source joins.

The strict fiber equation is a necessary closure condition only under
independent/free auxiliary inputs over R=k[p], with unchanged original
polynomial gauge structure. For nonfree derivative-image modules it is
a sufficient bounded test, not an automatic necessary condition. No
unrestricted no-go or irreducibility claim is attached to this gate.
