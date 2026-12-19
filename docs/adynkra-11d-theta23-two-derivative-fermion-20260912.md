# Two-derivative theta-23 fermion comparison

September 12, 2026.

## Status and scope

The full determining sector passes 12,355,200 coefficients on all
1,372,800 radical-degree-two sources, with zero residuals. An independent
1,024-source frozen-coefficient check also passes. Full memcheck,
synccheck, and two byte-identical ordinary replays pass. The ordinary
pair took 3.289 seconds including file IO. Final receipts are recorded in
`results/scalar_theta23_two_derivative_fermion_v1/report.json`; retrieval
integrity is recorded separately by the session auditor.

This is a homogeneous degree-six polynomial ambient extension of two
derivatives of the fixed constrained fermion comparison. It does not
change the target, gauge quotient, source constraint, or locality class.
Theta22 through theta14 are not proved by this calculation. The
all-level degree bound remains 2 <= d_min <= 16.

## 1. Exact covariant seeds

Let Wi be the unrescaled theta-24 Weyl operators defined in the theta-24
Weyl certificate. Their primitive versions Wi' have divisors

```
240, 120, 1800, 1800
```

for i=0,...,3. These divisors are checked over all r<=2 sources in the
sealed TH24WBR1 export. Every omitted r>=3 coefficient vanishes by the
null-boost support lemma. Let G0,G1,G2 be the primitive theta-24
four-form operators from its existing certificate.

Construct seven degree-four fermion operators by alternating over all
nine spinor inputs, applying the indicated component of 6 Q_C, then
applying P90=90 times the gamma-traceless two-form-spinor projector:

```
A0,...,A3 = P90 Alt9(6 Q_C,W Wi') / (540,1080,1080,1080),
A4,...,A6 = P90 Alt9(6 Q_C,G Gi) / (60,60,60).
```

The sealed TH23BAS1 export checks the primitive divisors, exact source
catalog, gamma-mask support, and projection of the independent target.
It stores all 1,590,160 r<=2 sources, not just constrained inputs.

Both incoming physical curvature targets have normalization (9/2) F_C.
Seven active omissions and the factor six in the fermion curvature
arrow give 189 F_C before target normalization. The independently
checked target divisor is 504, so the exported target is T=(3/8) F_C.
It is not defined by fitting the seven ambient candidates.

## 2. Frozen identity

E_e and L_e denote the same covariant degree-one exterior source
operators used at the previous levels, now acting on Lambda^9 S.
Set B0=sum b_i Ai, BE=sum e_i Ai, and BL=sum l_i Ai, where

| i | b_i | e_i | l_i |
|---|---:|---:|---:|
| 0 | -58014346077670292 | 5295962976012462 | -957509299035300 |
| 1 | -339155002357661314 | 7823062199534307 | -4478710874252010 |
| 2 | -513631515642780942 | -64750072134315447 | -33617907358558578 |
| 3 | 1715163795094916232 | 0 | 47831028542342100 |
| 4 | -600330680451262656 | 779150664484704 | 0 |
| 5 | 3581773479504709632 | 0 | 0 |
| 6 | -307180830378983616 | 0 | 0 |

The fixed operator is

```
R_fe = p_f (p_e B0 + BE E_e + BL L_e)
       + 742456202760 A0 E_e E_f.

R_fe | C = 1159585916419434240 p_f p_e T.

F2 = 8 / (3 * 1159585916419434240) SymTr0(R).
```

Composition acts right to left. The final operator has only constant
rational denominators. It requires neither an inverse momentum nor a
derivative Cartan projection.

## 3. Why the reduced check is global

The null-boost support lemma in
`adynkra-11d-null-boost-support-reduction-20260912.md` applies with k=9.
An input with r radical factors has weight r-9/2. A degree-six
operator into V tensor V tensor the gamma-traceless two-form spinor
therefore has output weight r+3/2. The target maximum is 7/2, so every
r>=3 input vanishes. The constrained comparison also kills J cubed.

On r=2, both derivative factors must be the positive null vector.
The curl factor is the positive null vector wedged with a transverse
vector-spinor in the +1/2 spinor eigenspace. Thus the nine Cartesian
components C_(0i), 2<=i<=10, determine it; antisymmetry and boost
weight fix the remaining vector-index components. The gamma-trace
relation is already enforced by P90. Its top space has physical
Spin(9) dimension 128, but checking all nine transverse components
avoids choosing an additional 128-coordinate basis.

The signed-permutation support determines the single possible output
spinor for each source and curl row. Consequently all 9*1,372,800
stored coefficients exhaust the r=2 comparison. Covariance extends
this fibre identity to every nonzero null momentum. No new claim at
the unsaturated origin is made.

## 4. Exact controls and arithmetic

The target mutation detects 10,823,824 nonzero residuals. Removing the
one-body part of L detects 12,062,320. The independent source controls
check 93,312 E entries against sorted exterior actions and 1,152 L sums
against the direct 55*9*9-term derivation; 1,125 one-body mutations are
nonzero in that direct comparison.

All final coefficients fit signed 64 bits, but their precombinations
do not. The observed maxima need 77, 73, and 70 bits. Precombinations
and final sums therefore use signed 128-bit device arithmetic.
With signed-32-bit input seeds, coefficients below 2^63, seven seeds,
81 E terms of size at most two, and 585 L terms of size at most 220,
a conservative final absolute-sum bound is below 2^117. The A0 E cache
uses signed 64 bits and is bounded by 81*2*2^31 before the outer action.
There is no clipping, floating-point rank test, or host-side algebra.

The exploratory fit had rank 16 with and without the target, at all
three checked primes, and its exact residual was zero. The first
coefficient serializer rejected a wide intermediate before primitive
gcd reduction. Computing that reduction in 128 bits yields the fixed
64-bit coefficient vector above. The frozen check and final exhaustive
check do not reconstruct or refit coefficients.

All mathematical arithmetic runs on the GPU. Compilation, file IO,
process management, and provenance hashing remain host work.
