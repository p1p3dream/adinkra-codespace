# Corrected filtered spectrum and the degree-26 family obstruction

## Scope and correction

The earlier filtered-spectral contract proposed a test, not an established
spectrum. Its q=+/-6 prediction 264^2 failed. The final v3 complete square
check gives A^2=660^2 I on q=+/-6 and 3960^2 I on q=+/-8, A=Omega/256.
All 23804 stored coefficients in these active rows were checked. The
complete 3140062-entry support/anticommutator checks also pass. An actual
matrix diagonal +1 mutation produces 3 square discrepancies.

For M_plus/minus=q(q^2-4s)(q^2-16s)[4095A +/-8B], with
B=product_(m=1,3,5,7)(q^2-m^2s), both q=+/-6 blocks are invertible.
Indeed 8 B(36)/4095 has magnitude 264, which differs from 660.
The q=+/-8 two-dimensional block has rank one. The +/-6 spaces each
have dimension 120. Thus rank(M)=241 and nullity(M)=65295 in the
65536-dimensional minimal module, not the old rank 121 prediction.

## Family, rather than only two selected operators

Consider g(q,s)[c A+P(q^2,s)], where g=q(q^2-4s)(q^2-16s)
and P=sum_(j=0..4) a_j s^j q^(8-2j). Coefficients may be complex.
For c=0 the previous polynomial-in-q,s obstruction applies, except for
the identically zero operator. For c nonzero normalize c=1.

Every independent undressed graviton datum must have a regular formal
continuation. The certified descendants jointly contain every q sector.
The fixed primitive-middle projection and spectral-annihilator argument
in the degree-16 mixed proof show that a missing squared-q sector in
the generic kernel is impossible, even allowing arbitrary higher-theta
and positive-momentum repairs.

The prefactor is nonzero at every odd sector. Since A is identically
zero there, P must vanish at q^2=1,9,25,49 when s=1. Thus P=b B.
A kernel at q^2=36 requires b^2 B(36)^2=660^2; one at q^2=64 requires
b^2 B(64)^2=3960^2. The first ratio is 660^2/3960^2=1/36, whereas
B(36)^2/B(64)^2=1/225. These cannot both hold over C. Therefore this
entire nonzero six-parameter degree-26 family is excluded for the stated
regular undressed-graviton lift problem.

The same argument applies to scalar polynomial prefactors that remain
nonzero along every odd q ray and along both +/-6 and +/-8 rays. It does
not apply to prefactors that remove an obstructing sector. In particular,
adding q^2-36s is a genuinely different test and is not excluded here.

## Exactness, arithmetic and failed history

V1 is a failed experiment. Its 240 square discrepancies reject 264^2.
An unrelated auxiliary rational-table calculation also had an unsafe
signed-64-bit intermediate at q=8. Its table is not accepted evidence.
The earlier sealed degree-16 proof uses a different safe intermediate.

V2 first reduces B(m^2)/B(64) to u/v and guards |u|<=7, |v|<=2027025,
then forms 3960^2 u^2 and v^2. It measures the actual spectrum, but its
old rank-121 fields remain unaccepted. V3 uses the actual checked square
identities and computes rank 241 from the certified sector dimensions.
All square sums contain at most 222 products bounded by 3960^2, below
3.5*10^9. The reduced rational numerators are below 7.7*10^8. No floating
point eigenvalue calculation or modular inference is used.

All four v3 modes pass with matching payload:
52e9f52e9c8047144e03bf389d88c2dbe8d2f6794e8ed5ea2095ef426b6c8ea1.
Normal 0.198204 s, replay 0.195225 s, memcheck 0.323883 s,
synccheck 0.304028 s. The validation runner's inherited unrelated
`typed_source_gamma_dictionary_verified` field is not a new source
comparison claim and is not used in this theorem.

This proves neither irreducibility nor absence of all constrained-parent,
compensator, derivative-dressed or gauge-subquotient constructions.
