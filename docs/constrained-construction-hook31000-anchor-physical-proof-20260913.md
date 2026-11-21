# Hook anchor: bounded join to the pinned physical convention

## Recovered convention, not a new basis solve

The existing exact B5-to-Majorana work already supplies the required spinor
basis. The new gate reuses the H1760MJ1 payload pinned to historical revision
6a39a5e5876bad61d7042c1fca56f882dcbe001c. Its source snapshots and exact basis
receipt are bound. The old notes explicitly recorded source drift; the current
working-tree Majorana recipe is not silently substituted.

The only new convention work is matching the hook anchor's rational Cartan
vector basis to those saved gamma matrices. The contract specifies the matrices
without arbitrary statewise phases. Exact Gaussian arithmetic verifies every
entry of

    R gamma_C(A) = sum_a L_(aA) Gamma_physical_upper(a) R,
    R=S inverse, L=eta M,
    M transpose eta M = G_Cartan.

The certificate checks2048 spin inverse equations,242 vector inverse equations,
121 metric entries,11264 gamma-intertwining entries and1024 charge entries.
All residuals vanish. Substituting the upper-vector map for the required lower
map produces128 residuals, so the vector variance is not interchangeable.
The spinor denominator is2: the payload stores2R and S. It also stores2M,2L
and the integral Gaussian inverse N=M inverse.

The initial compilation exposed an ambiguous result-structure name from the
included anchor producer. Qualifying it fixed the compilation before any
scientific run occurred. No rejected numerical run was reclassified as valid.

## Momentum and reality boundary

The inherited map sends z to physical spatial axis10. In particular,

    M z = e10,
    M v1 = -i(e0+e1)/2,
    M w1 = -i(e0-e1)/2,
    M v2 = -(e2+i e3)/2.

This is an exact complex basis join. The anchor is therefore transported to
p=e10, not silently to a real timelike rest momentum. A separate complex
Lorentz rotation could change that representative, but none is claimed here.
Majorana reality conditions must be imposed after this coordinate conversion;
real Cartan coefficients are not automatically real physical coefficients.

## Invariant pairing normalization

The checked charge identity is

    (2R) transpose C_physical (2R) = -2i C_Cartan,
    R transpose C_physical R = -(i/2) C_Cartan.

Consequently the degree12 exterior pairing pulls back with factor1/4096.
The anchor used the explicitly doubled hook metric(2G)^tensor5. The ordinary
physical hook metric eta^tensor5 pulls back with factor1/32 relative to that
choice. Thus, if both physical invariant pairings are used for the transported
embedding, its adjoint normalization is

    beta_physical = (32/4096)(-34496/5) = -539/10.

This is the algebraic consequence of the checked basis and charge identities,
not a separately expanded exterior calculation. The normalized left inverse
is unchanged as a map under coordinate transport. Keeping the old adjoint
scalar while changing both pairing conventions would be incorrect.

## Exact factorized row transport

Write A=exterior^12 R for the source-state coordinate change and
B=exterior^2 M for upper two-forms. If the source arrays instead represent
coefficient duals or lower-spinor derivatives, the corresponding dual or charge
conversion must be supplied explicitly; this statement does not identify them.

For each of the two anchor rows, let r_C be the exported source covector and
ell_C the matching highest target covector. Then

    r_P = r_C (exterior^12 S),
    ell_P = ell_C (exterior^2 N).

Together with the abstract transported extraction operator,

    L_P(p) = B L_C(Np) A inverse,

these give ell_P L_P(e10)=r_P. The two source rows remain
u45/8279040 and u10/39739392 before multiplication by exterior^12 S.
No giant exterior matrix needs to be constructed to specify this composition.

The producer exports both55-component target highest columns and dual rows,
with the column denominator4 explicit. All four row-column pairings are
checked: each diagonal pairing is1 and each off-diagonal pairing is0.
This verifies the small target factors rather than assuming their orientation.

## Scope

The bounded11-vector/32-spinor physical convention join is now established.
The full physical source rows have NOT been expanded or applied coefficientwise.
The physical-row completion flag, full-source-extraction flag and supersymmetry
join flag remain false. No D_lower h conversion, auxiliary closure, gauge
quotient or irreducibility theorem is inferred.

Scientific arithmetic executes on GPU. Compilation, orchestration, hash
verification, artifact I/O and proof assembly are host work. Four-mode
validation and replay equality are required by the separate receipt.
