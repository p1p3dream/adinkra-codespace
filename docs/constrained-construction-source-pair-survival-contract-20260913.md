# Fixed-pair actual constrained-source restriction

## Frozen source and operator

Inherit the precise two-constraint source, direct input arrays, physical e10
momentum and Gaussian conjugation from source-survival-contract-20260913.
The parent bounded-zero seal is
7ac894e5b7f4eec807cb6afe291809ee20e95c9349335c2321f29cb9b8785eb5.
Use only h0 and h5. Their T(p,p) vanishes at the reference ray, so the
actual U'_plus/minus values are exactly these degree16 fixtures. Neither
h10 nor its nonzero theta20 correction is included.

Set rho=2i, c_a=(-1)^popcount(a&21), chi_a=(-1)^popcount(a),
B'_(a,31-a)=rho*(-c_a chi_a), and Q'_a=partial_a-B'_ab theta_b.
Choose EXACTLY

    P0=Q'_0 Q'_31, P1=Q'_1 Q'_30.

The new witnesses sought are

    r560 Q'_i Q'_j Q'_k P0 P1 U'_pm,
    r45 Q'_i Q'_j Q'_k Q'_l P0 P1 U'_pm.

Q operators act rightmost first. P0 P1 therefore applies charges
30,1,31,0 in that order. Their weights sum to zero. Reuse only the existing
weight-compatible three/four-charge tails for h0 and h5:26 and344 tails.
There is no enumeration of all seven/eight-charge words or all pair choices.

All these states are in the actual common constraint kernel because that
kernel is Q'-stable. This is an evaluation of existing rows on genuine
constrained-source states, not a new ambient descendant inventory.

## Lefschetz explanation and non-scalar pair choice

Use L=sum_a c_a theta_a theta_(31-a),
Lambda=-sum_a c_a partial_a partial_(31-a). Then Lambda=L transpose in
the ordinary sorted-monomial coefficient pairing. The old primitive-graviton
certificate already checks Lambda h0=0; Lorentz covariance gives h5 too.
This gate independently checks Lambda h0 and Lambda h5 again on their
complete relevant theta14 weight bases.

The hook producer constructs L²(seed8). All subsequent Lorentz and Casimir
operations commute with L, so u45 is L²-divisible. Its theta13 descendant
is also L²-divisible; its theta11 descendant is L-divisible. Derivatives
commute with Lambda. This explains the previous pure-derivative zeros.
It also excludes the next Q5/Q6 tests: the theta13/theta12 outputs have
at most one creation, hence Lambda²=0; the theta11 output is primitive.
The theta20 repairs cannot reach those degrees in five/six steps.

A fully invariant scalar Q-pair is not the repair: in the old normalization
it is (Lambda+t Z+t²L)/2. Z commutes with L and Lambda, so it preserves
primitive middle degree. Squaring it does not produce the missing depth.
For a fixed pair the exact commutators instead are

    [Lambda,Q'_i]=-rho chi_i partial_i,
    [Lambda,P_a]=-rho² c_a(1-N_a-N_(31-a))
                =4c_a(1-N_a-N_(31-a)),
    P_a²=-2 B'_(a,31-a) P_a.

Therefore use TWO DISTINCT pairs, not the square of one. The pair-square
identity and the Lambda commutator are checked on every entry of all16
complementary-pair exterior factors. This does not guarantee a nonzero
final restriction; the actual contraction must be checked.

## Exact bounded implementation

Construct only the degree12,14,16 pieces of P0 P1 h. Its degree18/20
pieces cannot reach the rows in the remaining three/four charges and may
be omitted by degree. Independently assemble these pieces with source
scatter and target gather, checking the full arrays.

For each tail, compute both a row-oriented Q transpose sum and an independent
source-oriented Q sum. Keep the degree13 and11 components of r560 separate
in the payload and add them with the original relative coefficient, including
rho=2i and common denominator8279040. No conjugate transpose is used.

For a nonzero complete row-coordinate contribution, independently delete
that row coordinate and require the exact predicted change. Some tail
operators can vanish identically, so a control is not demanded for every
tail; nonzero controls must exist overall. Store all zero and nonzero results. Export separate piece counts, exact
cancellation counts, and the first nonzero explicit tail and reduced Gaussian
fraction. The normalization reduction runs on the device.
A conservative absolute-sum bound, checked before contractions, is

    1024 * sum(source basis sizes) * 784 * max_abs(source coefficient)
       < 4*10^18.

The factor1024 bounds16 paths, maximum coefficient16, and complex-component
multiplication. The existing row payload bounds its coefficients by784.
No modular or floating-point arithmetic is used.

Run memcheck, synccheck, normal, replay under the shared GPU lock. Pin parent
seals and all directly used input/proof/producer hashes. Nonzero proves only
survival of this specific channel in the existing constrained source at the
bound nonnull momentum. Zero proves only this fixed-pair experiment failed.
No full source annihilation, gauge descent, target SUSY join or irreducibility
claim follows. Do not expand additional pairs after a zero without a new gate.
