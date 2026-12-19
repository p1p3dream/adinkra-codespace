# Two-derivative theta-19 fermion comparison

September 12, 2026.

## Status and scope

The remote seal passes full memcheck, synccheck, and two identical ordinary
replays. The ordinary pair took 4.033 seconds including file IO. Every one
of the 4,717,440 determining coefficients passes at six distinct primes,
for 28,304,640 modular checks with zero residuals. Local and remote session-index audits pass all 50 suites. Both full
incoming helper exports have also passed local manifest hash checks.

This constructs the fixed constrained theta-19 comparison with two
additional derivatives, total polynomial degree eight. It does not prove
full 11D off-shell irreducibility. Theta-18 through theta-14 remain.

## Seeds and normalization

The sealed TH20BOS1 full tensor export supplies fourteen primitive Weyl
seeds and fourteen primitive four-form seeds. Their full-tensor divisors
are authoritative, not the different top-coordinate TH20TOP1 divisors.
The TH19BAS1 export defines twenty-eight degree-six operators Ai by
P90 Alt13(6 Q_C) descent and its recorded primitive divisors. It records
all 553,840 radical-degree-at-most-two source tuples and every curl row.
The old and new source catalogs and exact 4 KB indexing lookup pass
GPU consistency checks.

The independent incoming target is T20=(15/8) F_C. Eleven active
omissions and the factor six give (495/4) F_C. The checked divisor 1320
therefore gives T19=(3/32) F_C. The target is independently descended,
not fitted from the Ai, and satisfies the checked P90 eigencondition.

## Frozen formula

Write BE=sum b_i Ai, BL=sum l_i Ai, and BEE=sum u_i Ai. All unlisted
coefficients and the entire B0 family vanish.

| i | b_i | l_i | u_i |
|---|---:|---:|---:|
| 0 | -77333409444041367679296 | 34713865406859724800 | 5890427430880477122332 |
| 1 | 392671266282050123457648 | 0 | -25246046030505003985837 |
| 2 | -215539999481942673286320 | 0 | 8888755704656670783369 |
| 7 | 0 | 0 | 93780109559416153104 |
| 8 | 0 | 0 | -994253032664280474624 |
| 14 | 0 | 0 | -5917348370423166950988 |
| 15 | 0 | 0 | 689448401821846693026 |
| 16 | 0 | 0 | 45187759330117136742438 |

```
c = 159705720034491869426073600
R_fe = p_f (BE E_e + BL L_e) + BEE E_e E_f
R_fe | C = c p_f p_e T19
F2 = 32/(3c) SymTr0(R)
```

Composition acts right to left. All denominators are constant rationals;
there is no inverse momentum. The frozen canonical vector is
`results/scalar_theta19_two_derivative_probe_v1/cached_search_report.json.fit.bin`,
header TH19FW12, containing four groups of 28 coefficients and c.
The final verifier skips GPU work for identically zero families.

## Completeness of the fibre test

The source is Lambda^13 S. An input with r radical factors has weight
r-13/2. Polynomial degree eight shifts this to r+3/2. The dressed
fermion target has maximum boost weight 7/2, hence every r>=3 input
vanishes. The constrained source is locally J squared and F_C kills
J cubed. The separate null-boost support lemma justifies retaining only
r=2 for the identity and r<=2 for source-action intermediates.

There are 524,160 r=2 source basis elements. All nine transverse curl
coordinates C_(0i), i=2,...,10, with their exact spinor-mask support,
determine the top-weight output. Both derivative indices are the null
direction. Covariance extends the checked fibre identity throughout the
punctured complex null cone. No unsaturated-origin claim follows.

## Deterministic arithmetic and controls

The first basis ordering failed its rational reconstruction gate. No
identity was accepted from that attempt. Reusing the expensive GPU
coefficient cache with ordering EE,E,L,A succeeded at rank twelve.
The fit uses eight-prime device reconstruction and a bounded exact
residual check. An independent 1,024-source check freezes the same
coefficients, performs no refit, and detects 8,010 target mutations.

The full verifier uses six primes:

```
1000000007, 1000000009, 998244353,
1004535809, 469762049, 985661441.
```

The GPU checks primality, distinctness, coefficient magnitudes below
2^118, and prime product greater than 2^177. The E absolute-weight sum
is at most 338; L at most 275990; EE at most 114244. With signed-32
seed coefficients and 28 seeds, each integer residual is bounded by

```
28 * 2^118 * 2^31 * (1 + 338 + 275990 + 114244)
+ 2^118 * 2^31 < 2^174.
```

Zero residues therefore imply exact integer zero, not a probabilistic
prime screen. Modular products and partial sums have safe signed-64
bounds. Source term counts are degree-derived: E has 169 terms and L
has 1261 terms, checked by static assertions.

The full target mutation detects 4,097,520 coefficients. Omitting the
one-body contribution to L detects 4,643,408 first-prime residues.
Independent sorted exterior controls check 194,688 E terms; 1,152
uncompressed direct L controls agree and 1,145 detect the one-body
mutation. Every launched final-verifier kernel has checked zero static
shared memory and no dynamic shared allocation. Full-source memcheck
and synccheck supplement unique-slot/atomic write ownership reasoning.

Coefficient, source-action, bound, primality, and residual arithmetic
runs on the GPU. Host work is compilation, process orchestration, file
IO, serialization, and provenance hashing.
