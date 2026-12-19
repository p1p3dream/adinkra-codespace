Source digest: 660d912aca0b6542655e5b2494c0cabce84cbd1fa73cea9ff10ff50f8472e056

Original independent review, omitting routing headers and private work paths.

# Hand audit of ACTUAL117.md (the actual single117 submodule over all eleven momenta)

## Receipt

- File audited: docs/11d-offshell-work/P05/p05_scalar_U_level_six_20261213/comparison_tower/ACTUAL117.md
- sha256 a1f245b21ac049c3b0df3ea63644b424ed33c57ccd5c9ec1827484b61eaaa5f2, recomputed locally and matching. The file has 197 lines, and all of them were read.
- No repo edits and no jobs. The only computation was inline integer arithmetic.
- The archived premises were taken as given and not re-audited. They are listed at the end.

## Verdict

PASS on the internal logic. Given its archived premises, the note reaches the strict modulo-gauge criterion in the **saturated, rational-T** sense on the full eleven-momentum family. It also correctly excludes an ordinary vertex and an ordinary single-field action. I found no internal error.

## Section 1 (construction)

- d: N -> A4 is injective as a module map. It is injective at generic, non-null momentum (no on-shell states off the cone), and N is torsion-free, so the kernel is torsion and therefore zero. This checks.
- D3 D2 = 0 puts D2 A2 inside P, so M = N intersected with U equals P / D2 A2. This checks.
- N/M and A4/S are torsion-free by saturation.
- S, P and M are charge-stable because membership is generic membership and V is invariant. The brackets close on representatives before equations, and M is a charge-stable submodule of N, so the brackets close on M. This checks.
- The defining rows come from cleared denominators of V, not from scaling the image. That distinction is stated correctly.

## Section 2 (identification with the selected lattice)

- Descent is by injectivity of d as a module map on N, which is torsion-free. Agreement of the composites in A4 forces agreement in N. This checks, and it needs no chain-map sections.
- A subbundle inclusion equals the intersection with its generic span, so M and S agree with the selected pair on the puncture. This checks.
- A saturated submodule of a reflexive module, with torsion-free quotient, is reflexive: it is S2 by the depth lemma. Hence the selected pair agrees with the reflexive prolongations at the vertex. This is correctly stated without base change.
- No extra bad momenta:
  - Torsion-free quotients over a regular ring are free at height-one primes (DVRs), so the nonfree locus is closed of codimension >= 2.
  - It is Spin(11)-invariant.
  - Every nonzero complex momentum orbit has dimension 10: the quadric p^2 = c for c nonzero, or the punctured cone. A closed invariant set containing a nonzero point would therefore have codimension <= 1.
  - So the nonfree locus is contained in {0}. This checks; it uses absolute orbit dimensions correctly.
- d: M -> S is an isomorphism at every non-null point. This checks.

## Section 3 (rank and saturated irreducibility)

- Field rank 73,400,320 = 1120 x 65536 (two 560s). On the normal trait this splits as 73,400,064 units plus 256 simple delta factors, and 73,400,064 + 256 = 73,400,320. This checks, and the 256 matches the 44 + 84 + 128 wave.
- Saturated irreducibility:
  - An equivariant saturated submodule is determined by its fibre at the pinned point.
  - That fibre is U x X' with X' a Spin(10)-stable subspace of 560 + 560'.
  - The two 560s are exchanged over the rational norm field, so a rational submodule cannot take just one of them. Hence the rank is 0 or full.
  - The logic is correct, given the cited matched-saturated proof and the exchange claim.
- **Consistency with GAUGE-JUMP and INVISIBLE117, worth stating in the note.** Both 560s are spinorial, so X has a single parity, and the J operator (z times the normalized charge volume) acts by a single scalar on X. It therefore does not split M. This is exactly what those notes require: saturated irreducibility forces d >= 210, and here d >= 42,966. The picture is coherent. Also note that M is itself an invariant saturated submodule of intermediate rank inside N, consistent with N (d = 88) being saturated-reducible.
- The unrestricted presentation exists by finite generation plus reductivity. It is an existence statement, not a printed basis. This checks.

## Section 4 (what does not follow)

- P is not free at the vertex. If P were free, D2 into P would keep its generic rank, and its rank at zero would be at least that of the composite into A3 at zero, so the jump would be at most the old 88. That contradicts GAUGE-JUMP's 42,966. This checks, and GAUGE-JUMP's hypotheses (n = 3, height 2 absent) hold for X = 560 + 560'.
- Intrinsic evaluation. From 0 -> M -> S -> Q -> 0, tensoring with the residue field makes ker(M/mM -> S/mS) a quotient of Tor1(Q, k). If all 13 Tor1 types have doubled first coordinate >= 8 (cited receipt), while ordinary field classes have first coordinate <= 4, then every equivariant map between them is zero by Schur. So the comparison to ordinary H3 at zero is zero. This checks, given the receipt.
- The extension to any coherent pair with a regular puncture comparison follows by adjunction with the direct image, since the targets are reflexive direct images. This checks.
- The Ward-kinetic exclusion: delta-divisibility on the 256 crossing columns in Smith bases checks. The final exclusion rests entirely on the cited opposite kinetic test and its signed reciprocity and covariance hypotheses, which I did not audit.

## What is reached, excluded, and not decided

**Reached.** Given the archive premises, the actual single117 copy M inside the ordinary incoming parent is a strict polynomial charge module modulo gauge over all eleven momenta, closing before equations. Its equations have exactly the ordinary nonzero-null wave and no kernel off the cone, and it has no invariant saturated submodule of intermediate generic rank over rational T. That is the strict modulo-gauge criterion in the saturated sense.

**Excluded.**
1. Any finite presentation with this generic inventory having an ordinary vertex: the gauge jump is at least 42,966, and there are at least 66,781 invisible classes under regular equations.
2. P free at the vertex.
3. The intrinsic comparison to ordinary H3 at zero is zero, not an isomorphism.
4. A regular reciprocal Ward kinetic with exactly this wave and a nondegenerate ordinary first normal. This one is conditional on the cited kinetic test.

**Not decided.**
- Absolute simplicity after adjoining sqrt(p^2), where the two 560s separate.
- Simplicity at each momentum, and absence of proper full-rank submodules.
- Split or integral irreducibility.
- Any action or interacting theory.
- The relation to the GLOBAL731 mixed reduction of the ambient parent. M is not identified with it.

The "irreducible" claim holds only relative to the rational polynomial ring. The note should keep "over rational T" next to every use of "irreducible".

## Archived premises taken as given (not re-audited)

- OPPOSITE.
- The accepted selected descent: the punctured null review 20261208, including section 3.
- The single117 rational witness, digest 536678635608d77762935a21dca7247a47f5bf1c54869dc598e9b7d5291ae3b0.
- Chain-projection naturality, 20261203.
- The matched saturated irreducibility proof, 20261209, including the rational exchange of the 560s.
- The 13 Tor1 types receipt (relations.json) and the base-change calculation.
- The ordinary comparator, 583.
- The ordinary first-normal transport.
- The kinetic test, 20261209.
- The strict_parent README.

The most load-bearing are the rational exchange of the two 560s (which is what makes the rank 0 or full) and the Tor1 first-coordinate bound (which is what makes the vertex comparison vanish).
