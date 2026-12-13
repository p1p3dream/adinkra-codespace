# Middle Fock grade j8: two descended candidates

This is a source-only construction at the marked p=k−2ℓ. It uses the independently qualified native three-form-to-pair maps at the declared split good prime, not physical seed data or pole observations.

## Degree-eight map and normalization

Start from the [signed j6 map](../p05_117_spinor1408_degree6_20261209/README.md), whose geometric output for source chirality ε has chirality −ε. Write it as F6(X)=Σ_I e_I⊗Y_I(X). For the marked native pair map E and metric-dual screen three-forms α_d, α^d, define

    F8(X) = Σ_(d,I) (E(α_d)∧e_I) ⊗ Π560(Γ(α^d)Y_I(X)).

Thus the four successive screen operations from the j4 and j6 construction are the projected adjoint insertion, projected insertion, projected Γ3, and projected Γ3 again. At every stage wedge only the marked native creators, never vector indices across the stages. Put the new pair before the prior creator mask and reorder into increasing labels with the exterior permutation sign. The last Γ3 restores geometric chirality ε, agreeing with the +1 center scalar on exterior degree eight. The geometric compact vacuum anchor is therefore (1+εcZ)P0(w128⊗seed)/2. The unrescaled Hε=P560,ε(v*) and the j2 normalized a,b and spin slots are unchanged. No further factorial or normalization is introduced.

## Exact J-positive projection on raw rows

For a reference map F, J(F)=SFA, where S multiplies each raw output of physical radical count d by (−1)^d, while A multiplies each input of boost grade μ by (−1)^(μ−7/2). The degree-eight number projector is preserved by J, since 16−8=8. The exact projector is F↦(F+J(F))/2. At v* the grade μ=−3/2 gives A(v*)=−v*, hence

    F_+(v*)[raw d] = ((1 − (−1)^d)/2) F(v*)[raw d].

Every odd raw row keeps its split coefficient unchanged, and every even raw row is zero. In particular do not halve a materialized odd raw row again, and do not double it if computing both halves together. In the reference Laurent convention its exponent is d−5 on v*: d=1,3 are forbidden, and d=5 is the ordinary normalized read after independent regularity and physical comparison. For another input boost grade use its own A sign, not this special formula. No such rows are evaluated here.

The archived split middle dimension is ten. The native center exchanges under S and the two center-eigenspaces each have dimension five; the involution exchanges them. The J-even middle space thus has dimension five. The present construction gives two independent candidate directions under the source qualification, not a frame of all five.

## Particle-hole mates and a nonzero separator

With the marked creator C_i(c) and dual B_i(c), S C_i(c) S=−C_i(−c)=−4h_(15−i)B_(15−i)(c). On an ordered creator mask I this removes the reverse labels from the ordered top, sending I to the complement of reverse16(I). The sign of the successive dual removals is (−1)^(Σ(15−i)−binom(8,2)); the remaining scalar is the product of eight factors −4h_(15−i), a unit. The accompanying map from the vacuum multiplicity factor to the top multiplicity factor is invertible. This mask test need not guess its geometric phase.

At mask 383 the two proposed split halves each have ten nonzero ambient terms. Their lex-first key (a,b,spin)=(1,7,0) reads 53722 on source/geometry ε− and 49354 on ε+, modulo 65521. The finite-ring trace and chirality identities were tested. Neither branch vanishes at this good prime.

The two proposed halves are not particle-hole mates up to scalar: the ε− leaf at mask 1774 is zero, whereas the ε+ leaf at its reflected mask 34975 has eight nonzero terms. The invertible particle-hole geometric factor and unit sign cannot turn this zero into a nonzero. This also rules out proportionality of the two J-even directions: in opposite center sectors such proportionality would require the corresponding split halves to be mates. At the declared DVR both halves are primitive because of their unit witness entries. A fraction-field proportionality must therefore have valuation zero, so reduction of this proposed identification cannot evade the unit/nonzero separator. This is a source-tensor argument, not a rank claim on physical rows.

The rational tensor formula has unit denominators at the declared split prime: the pair table, inverse screen metric, fixed chirality split, and gamma trace projector use only denominators from the preceding admitted constructions. The input j6 TSV is their fixed reduction. This specifies the lift and why a unit control survives in characteristic zero; zero of a bare residue is not itself asserted to lift to an exact zero.

## Bounds and reproduction

The six-mask input leaves ten free creators, or 45 compatible two-pairs per mask. The exact pre-cancellation counts are:

| Source ε | Input six-masks | Pair products | Sparse Γ3/projector applications | Reachable eight-masks |
|---:|---:|---:|---:|---:|
| −1 | 2,987 | 134,415 | 1,075,320 | 9,991 |
| +1 | 3,621 | 162,945 | 1,303,560 | 11,607 |

Compile check.rs with rustc --edition=2021 -O -C overflow-checks=yes. The arguments are the SQPGATE1 device SHA-256 330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b, the exact pair120 TSV SHA-256 3d7e83cc25f394b3e33adcfdac886d24ebb6a8009b83c11d2661d4fadb10e24a, and the admitted j6 modular TSV SHA-256 11c03c2614b5ee9f98fd3062354953c11f2182c5e8f1f62a18ede229b50f4e58. Append full for the bounded table export. The export is partitioned by native eight-mask and merged deterministically with two distinct source IDs; diagnostic controls print separately.

The bounded controls also reproduce at 65537 with c=256, using the independent regenerated j6 reduction and compiling j8 with --cfg second_prime. Mask 383 gives 59060 and 24107 at the same lex-first key; the reflected-mask separator 1774/34975 repeats with 0/8 terms. This is a second specialization check, not an assertion that all modular zeros are characteristic-zero zeros.

The completed primary table has 241,990 nonzero coefficient rows. Source ε− gives 5,331 native masks, 71,870 compact-128 rows and 49,224 compact-432 rows. Source ε+ gives 5,067 native masks, 72,368 compact-128 rows and 48,528 compact-432 rows. Its column order is source_map_id, source_chirality, geometric_chirality, compact_dim, creator_mask, a, b, spin, coefficient_mod_65521. Both source and geometry chirality are the same for each j8 branch. These are two split sources; the J-even rule above is a raw-row evaluation rule, not an extra coefficient applied to this source table.
