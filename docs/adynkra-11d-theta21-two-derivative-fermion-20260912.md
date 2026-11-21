# Two-derivative theta-21 fermion comparison

September 12, 2026.

## Status and scope

The frozen formula passes all 12,355,200 determining coefficients,
each at six distinct primes, with zero residuals. The independent
1,024-source frozen check also passes. Full memcheck, synccheck, and two byte-identical ordinary replays pass.
The ordinary replay pair took 5.655 seconds including file IO. The
receipt is in `results/scalar_theta21_two_derivative_fermion_v1/report.json`.
Local and remote session-index integrity audits pass all 47 suites.

This extends the fixed constrained comparison by two derivatives at
theta-21, with total polynomial degree seven. It does not establish an
off-shell formulation or full 11D off-shell irreducibility. The remaining
construction levels are theta20 through theta14.

## Exact seeds and target

The incoming full theta-22 export TH22BOS1 supplies seven primitive
Weyl operators Wi and seven primitive four-form operators Gi. These
use full-tensor primitive divisors, not the different top-coordinate
normalizers in TH22TOP1.

```
Ai     = P90 Alt11(6 Q_C,W Wi) / di,       i=0,...,6,
A(i+7) = P90 Alt11(6 Q_C,G Gi) / d(i+7),  i=0,...,6.

d = (540,540,540,540,540,540,540,
     180,180,180,180,36,180,36).
```

Every Ai has degree five and is gamma-traceless. The sealed TH21BAS1
export includes all 1,505,296 r<=2 sources and every curl coordinate.
Its old and new source catalogs and its 4 KB exact indexing lookup
pass device consistency checks. Both helper exports pass their full
remote memcheck, synccheck, and exact replay gates.

The independent physical target is descended from 3 F_C with nine
active omissions and the factor six, giving 162 F_C. Its checked
primitive divisor is 864. Hence T21=(3/16) F_C. It is not a fitted
linear combination of the ambient seeds. P90 T21=90 T21 is checked.

## Frozen identity

Let BL=sum l_i Ai and BEE=sum u_i Ai. The coefficients are:

| i | l_i | u_i |
|---|---:|---:|
| 0 | 9879025296917156778044315113536 | -351020362060796764610134924992 |
| 1 | -31560931558108945292230423965024 | 3581352611887866579830689864992 |
| 2 | -336263043451352853631697471152800 | -12547351016669817790866762654240 |
| 3 | 0 | 0 |
| 4 | 0 | 0 |
| 5 | 0 | 0 |
| 6 | 0 | 0 |
| 7 | 9601825064290268409853690916514 | 2289276058306146987680758499944 |
| 8 | 57358063156903580008142187646965 | 13550633635341859699688754173060 |
| 9 | 577717104624173610442053192056313 | 136611760594962457283097094283988 |
| 10 | -807307821240935616912997697566122 | -190848951974716447055168544805512 |
| 11 | 1664300908488908776031594472096 | 387553251838566743842587451776 |
| 12 | 0 | 0 |
| 13 | 0 | 0 |

Set

```
c = 15121776677433826728627885345177600
R_fe = p_f BL L_e + BEE E_e E_f.
R_fe | C = c p_f p_e T21.
F2 = 16/(3c) SymTr0(R).
```

Composition acts right to left. All denominators are constant
rationals. No inverse momentum is introduced. The zero B0 and BE
blocks are explicitly checked by the final verifier and omitted from
its kernel work and cache allocation.

## Why this finite check proves the identity on the punctured null cone

For k=11, an input with r radical factors has boost weight r-11/2.
A homogeneous degree-seven map into two vector factors and the
curvature spinor therefore has output weight r+3/2. The target's
maximum weight is 7/2, so every r>=3 coefficient vanishes. The fixed
physical comparison also annihilates J cubed.

On r=2, both derivative indices are the positive null direction and
the curl factor is p wedged with a transverse gamma-traceless
vector-spinor of positive spinor weight. All nine C_(0i) coordinates,
2<=i<=10, with their exact signed-permutation spinor support determine
the map. There are 1,372,800 r=2 source basis elements.

Thus checking all 9*1,372,800 determining coefficients exhausts the
constrained fibre identity. Covariance propagates it throughout the
nonzero complex null cone. No unsaturated-origin conclusion is added.
See the separate null-boost support proof for the reduction argument.

## Exact arithmetic, not a probabilistic prime screen

The first four-prime reconstruction was too small for this formula.
Eight-prime, 256-bit device reconstruction recovers the rational fit;
its normalized intermediate coefficients need up to 112 bits. Direct
signed-128 residual accumulation then fails its height gate, correctly.
Cancelling rational factors before coefficient normalization avoids
unnecessarily large intermediate least common multiples.

The final verifier does not reconstruct or refit. It checks that every
frozen coefficient has absolute value below 2^118, that the first two
coefficient blocks vanish, and that its six primes are distinct primes:

```
1000000007, 1000000009, 998244353,
1004535809, 469762049, 985661441.
```

For an input coefficient bounded by 2^31, the sum of absolute weights
in E is at most 121*2=242. In L it is at most
11*110+55*16*220=194810. Hence each integer residual is bounded by

```
14 * 2^118 * 2^31 * (1 + 242 + 194810 + 242^2)
+ 2^118 * 2^31 < 2^172.
```

A three-limb device multiplication checks that the product of the six
primes exceeds 2^177. Zero residues at all six primes therefore force
the integer residual to be zero. This is a deterministic bounded-CRT
certificate, not an inference from several favorable evaluations.
All modular products and partial sums have separately safe signed-64
bounds; the largest source-action sum is below 2^48.

The verifier performs 74,131,200 modular coefficient checks. A unit
target mutation detects 10,823,824 nonzero coefficients. Omitting the
one-body part of L detects 12,177,008 nonzero residues at the first
prime. Independent sorted exterior controls check 139,392 E terms;
1,152 direct uncompressed L sums agree, with 1,127 nonzero one-body
mutation controls. The independent frozen sample detects 8,032 target
mutations and performs no fit.

All coefficient, reconstruction, primality, bound, and residual
arithmetic runs on the GPU. Host work is compilation, orchestration,
file IO, and provenance hashing.
