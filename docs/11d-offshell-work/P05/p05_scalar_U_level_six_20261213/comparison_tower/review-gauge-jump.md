Source digest: 81154c9ad1700c77eb6dccfc86484ec2e33f8c96b1109515f44a4cf108096667

Original independent review, omitting routing headers and private work paths.

# Hand audit of GAUGE-JUMP.md, WAVE3.md and MIXED.md

## Receipt

All three files are in docs/11d-offshell-work/P05/p05_scalar_U_level_six_20261213/comparison_tower/. I recomputed each sha256 locally and read every line of each file.

- GAUGE-JUMP.md: sha256 6a810061f0158a6fc0c741c6feed301562ecc6367af4806cb0d860bdf07f5792, which matches the hash you sent. 119 lines.
- WAVE3.md: sha256 13587c07f93b3f5880356f88343329921e6499df29a6516be735e0e2df09a679, recorded here. 175 lines.
- MIXED.md: sha256 b313e9486ab5986bbb5ca54d0667efde4bca45fc9d914e10184744ba5d31a2a4, recorded here. 97 lines.

No repo edits and no jobs. The only computation was inline exact Weyl and Klimyk arithmetic, a few seconds, written from scratch without repo code. Cited notes were not re-audited. They are listed under "Dependencies" below.

## GAUGE-JUMP: PASS

- d = dim(M/mM) - rank M is exactly the rank loss of the first incoming matrix from generic momentum to zero. Gauge-for-gauge terms and constant unit pairs do not change it. This checks.
- On a formal line p = t u, the saturated relation image over k((t)) is a Spin(10)-module of dimension d. Its reduction (the space of leading coefficients) carries the same character. So if d < 210, no constituent has doubled first coordinate >= 6, and P0 has the generic torus characters at heights >= 6. This checks.
- D5 minima, recomputed independently over all five simplex vertices (doubled first coordinate, minimum dimension):

  | first | minimum |
  |---:|---:|
  | 6 | 210 |
  | 7 | 2640 |
  | 8 | 660 |
  | 9 | 7920 |
  | 10 | 1782 |
  | 11 | 20592 |

  The minima rise within each parity, so the minimum over first >= 6 is 210, and the table in the note is correct. Notable entries are 210 = (6,0,0,0,0), the traceless symmetric cubics on 10 (220 - 10), and 1782 = (10,0,0,0,0), the harmonic quintics (2002 - 220).
- Longitudinal step. b(u) is the coefficient of t, which is a leading coefficient of the saturated image, so its height is at most 5 for transverse u. The identity b(Au) = A b(u) - (A.b)(u) holds because B is Spin(11)-stable. A has doubled height weight +-2, so b(Au) has height at most 7, and these Au span the height plane. Hence every linear relation has output height at most 7. This checks.
- Top argument. m = n + 8 >= 8, so the top-to-top bracket identities and both longitudinal squares have output at height m >= 8, which is above 7, and they are literal. Height m - 1 >= 7 >= 6 carries the generic character, so dim U1 = 16 dim T0. The INVISIBLE117 L/R contradiction then goes through unchanged. Note for the reader: for n = 0, linear relations can reach height m - 1 = 7, but the argument never uses a bracket output at m - 1, so nothing breaks. One sentence saying so would preempt the question.
- Ordinary gauge d = 11 + 45 + 32 = 88. The parts are the symmetric gradient (rank 11), p wedge on 2-forms (55 - 10 = 45) and the spinor gradient (rank 32), all vanishing at zero. Unit pairs leave d unchanged. A momentum-free quotient whose kernel splits over T leaves d unchanged: (dim M0 - dim C0) - (rank M - rank C). So GLOBAL731 preserves d = 88 < 210. This checks.
- 117 price. n = 3 and height 2 is absent, which closes the item I flagged in the INVISIBLE117 audit. The D5 character of the relation image is invariant under the last-sign flip: P0 extends to B5, and Lambda(16') = Lambda(16*) = Lambda(16) because the determinant is trivial. Spinorial D5 weights have last coordinate +-1/2, never 0, so every spinorial constituent reaching 11 has a distinct flip partner. The total is 2 x 20592 + 1782 = 42966. This checks, and the bound is separate from 66781, as the note says.

## WAVE3: PASS on the parts checkable by hand

- Exactness of the socle. Cl16 x Lambda(16) is Frobenius, so injections between projectives split, and the radical socle is exact on the split positive resolution. This rests on the NULL-ORDER height-one splitting, which is cited.
- At j = 3 there is no quadratic source. dim Sym^3 S = 816 = 672 + 128 + 16, which matches Z + B + norm^2 S. I checked the dimension only, not the decomposition. F* x (Z + B) has one invariant through Z. B = 672 is not in F.
- Quartic overlaps, by explicit Klimyk under Spin(9):
  - S x Z = 924 + 594 + 231 + 44 + 126 + 84 + 36 + 9. It contains 44 and 84 once each.
  - S x B = 2772 + 4158 + 2772 + 924 + 126. It meets none of 44, 84 or 128.
  - So the only F overlaps are the 44 and 84 from S x Z, as stated.
- The 84 averaging matches my earlier check. Three terms vanish. Six symmetric traceless 4-blades each have mean square (0 + 2 x 16)/(16 x 18) = 1/9. The average is 2/3, not 1. The 44 has no A, so q_j = 0.
- The wave identification needs the cited 256 nonzero-null kernel: the invariant F copy lies in the kernel of the outgoing differential and has the full dimension 256.
- Test vector and jet bounds. The s powers combine to s^(15/2) with no square roots left. Only orders 0 through 3 of pi are needed, since Omega_Y raises height by 16 and h_i sits at -3. The heights are -2 + 2r, and a primitive 44 needs doubled height >= 4, giving r = 3..10. This checks.
- The ambiguity bound (the invariant multiplicity of Omega_Y C is at most 3, dropping to 2, 1 and 0 below heights 19, 15 and 13) follows arithmetically from the socle multiplicities 1, 0, 1, 1. I did not recompute those multiplicities; they come from ten_wave3_socle.
- Scope is correct. WAVE3 gives a test for a given map, not a claim about all maps.

## MIXED: PASS as a criterion

- Injectivity of e follows from generic perfection plus torsion-freeness. Depth >= 8 at zero follows from Auslander-Buchsbaum with projective dimension <= 3 over 11 variables.
- R(-p) is locally free off the origin and has depth >= 2 at the origin, so it is S2 and torsion-free, hence reflexive. It therefore equals the intersection of its height-one localizations, so the lift k = e^(-1) q^* is regular as soon as it is regular at every height-one prime. This checks.
- Height-one analysis. Outside (p^2), e is an isomorphism (cited: locality README). At (p^2), e is a diagonal of units and simple p^2 entries (cited: transported comparison, with the first normal invertible on the 256). Given these, a row of q^* is divisible exactly when it vanishes on the wave coordinates modulo p^2. This checks.
- The T-section s exists because C is T-free. The retraction r -> (c -> e(r)(s(c))) sends k(phi) to q^*(phi)(s c) = phi(c), so k is T-split. The pairing becomes block diagonal, and the fibre radicals (583 and 256) and nonunit normal data are preserved. This checks.
- C non-H-projective and 1408 or 4224 generator types are consistent with GLOBAL731, which uses 1408 only and is not an H-splitting.

## The ambient full-module chain (GLOBAL731 + WAVE3 + MIXED)

Given the dependencies below, the chain gives an actual strict mixed reduction of the ordinary incoming parent. GLOBAL731 supplies a T-free strict C with pi(W) = 0. MIXED then lifts pi^* strictly and produces a smaller strict pair with the 583 and 256 fibre data intact. So the ordinary strict pair is NOT minimal under mixed reductions. GAUGE-JUMP adds that d = 88 survives every such removal, so saturated irreducibility is unattainable at every stage, before or after. Neither note claims a self-dual multiplet, an irreducible remainder, or dynamics.

## Dependencies taken as given (not re-audited)

- OPPOSITE: the two strict parents and their cross pairing.
- NULL-ORDER: the height-one splitting.
- GD-WAVE: the orbit and faithful extension.
- VOLUME19.
- The 256 nonzero-null kernel note.
- The locality README: e is an isomorphism off (p^2).
- The transported comparison: simple p^2 normal entries.
- Indecomposability of N.
- The Sym^3 S decomposition. I checked only its dimension.
- ten_wave3_socle: the multiplicities 1, 0, 1, 1.
- ten_jump.rs: superseded for the table by my independent recomputation.

The two most load-bearing are the simple-p^2-divisor claim in MIXED and the 256 identification in WAVE3. An external auditor should be pointed at those first.
