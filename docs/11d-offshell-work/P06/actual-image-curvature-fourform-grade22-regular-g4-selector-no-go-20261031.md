# Homogeneous grade-22 four-form source: constrained line and null-selector obstruction

> **STATUS: original correction argument withdrawn; replacement scoped obstruction proved.** The argument below omitted the Spin9-active third Morita dual spectator. The complete 20-line ambient (N=1) row test subsequently excluded a first-selector preimage for this one grade-22 line. See [the replacement proof](actual-image-curvature-fourform-grade22-complete-ambient-n1-selector-row-20261031.md). Do not cite the first-two-factor exclusion below as the proof.


**Scope.** This is a result for polynomial, Spin(11)-equivariant maps from the old regular four-form curvature module into the scalar-superfield source, homogeneous at grade `theta degree - 2 × momentum degree = 22`. It is not a no-go theorem for other grades, mixed-grade corrections, compensators, or other parent constructions.

## Complete regular source family

The exact character inventory has nine Hom channels at momentum degrees `q=0,...,4`. Over the polynomial ring, `ker P_G=ker i_p`, where `P_G=epsilon_p i_p`. Restricting to that regular kernel leaves precisely four maps:

| q, theta | target channel | relation-descending map |
|---|---|---|
| 1, 24 | `00100` | `i_p A` |
| 2, 26 | `00010` | `P_G A` |
| 3, 28 | `00100` | `p² i_p A = i_p P_G A` |
| 4, 30 | `00010` | `p² P_G A` |

The other `00010` maps do not vanish on generic-nonnull transverse four-forms. The q2 `20010` and `10002` channels also do not vanish there: for `p=z`, `A=v1∧v2∧v3∧v4`, the exact nested-root actions on `z²⊗A` give `E_e1²=8 v1²⊗A` in the unique `20010` highest line and `E_e1 E_e5=8 v1v5⊗A` with nonzero pairing against the unique `10002` highest line. The character multiplicities and both transverse projections have separate exact receipts.

## Constrained source and generic-nonnull image

The four maps, ordered as q2 `P_G`, q3 `i_p P_G`, q4 `p² P_G`, then q1 `i_p`, have a full-row `M_±/N_old` matrix of rank three in both branches. Its unique primitive kernel is

`(10, -24, -154, 3)`.

The new q1 theta24 source has 728 exact terms. Its GPU stream passed normal, replay, memcheck, and synccheck with byte-identical binary/report outputs and zero sanitizer errors. The exact joined Fhat image of the constrained line has 548 nonzero cells on the longitudinal Spin(10) highest input, with first cell `77186 = -1,140,480`. Spin(11) covariance and polynomial density extend the constrained source identity globally. The nonzero highest image gives a generic-nonnull longitudinal `120` image, but this is not yet a physical-null selector statement.

## Correct common physical-null input

Use `p(s)=v1+s w1`, `p²=s`, `B=v2∧v3∧v4`, and the single parameter `A'=w1∧B`. Then `i_p A'=B/2` and `P_G A'=p∧B/2`. Twice the constrained source has exact split-frame jets

```
s⁰:  10 (L²/2) Z4(v1∧B) + 3 (L³/3!) Z3(B)
s¹:  10 (L²/2) Z4(w1∧B) - 24 L Z3(B) - 154 Z4(v1∧B)
s²: -154 Z4(w1∧B).
```

Their intrinsic source blocks have `h=2,4,6` and supports `92,756,92`. The archived Spin rotor sends the h2 block to 368 unit-frame terms. With the cyclic convention, the tested radical action is graded right action, evaluated in the order `F · T · r`. It gives a nonzero h2 type-`768` target: Fock input `54817`, output `26898 = +93,265,920`. A second input gives output `27070 = -41,902,080`; a one-unit source mutation changes the first target by `+14,530,560`. The independent replay confirms the common input, rotor, PBW order, both cells, and mutation.

At the preceding h1 layer, the tested first-two-factor type-768 correction is the unique copy in `84⊗16`. Its exact typed export has a nonzero `N_old` residual at dual Fock column 15, so that reduced copy is excluded from both constraint branches. The earlier inference that it was the **only total-type768 correction** omitted the third Spin9-active Morita dual spectator. Other reduced types can couple to that spectator. Whether the displayed h2 target admits a constrained intrinsic preimage is therefore **open**, and the prior grade-22 selector no-go is withdrawn.

The earlier one-column N1 diagnostic, `actual-image-curvature-fourform-grade22-h1-type768-correction.json`, is explicitly rejected for this inference: it used a charge `-1` column on which both the constraint and Fhat vanished trivially. The typed dual-column-15 test supersedes it.

## Exact receipts

- Regular relation inventory: `actual-image-curvature-fourform-grade22-regular-relation-inventory.json`, SHA `69f4687f4dcd6d6ed85c423e997c38641852f6cdec0a4f097db0a4b5ee52e40a`.
- Independent complete Hom/relation replay: `actual-image-curvature-fourform-grade22-relation-hom-independent-audit.json`, SHA `775beaf60605dff806ff0babf03e7fb5e6bc2963160a7db1a00eb3c112dc361a`.
- Independent q2 transverse projections: `...grade22-q2-20010-transverse-independent-audit.json` and `...grade22-q2-10002-transverse-independent-audit.json`, SHAs `46635904a279c51142427c9c027f32a16729a8a5eea194d1b522aad3fce79bff` and `f65dbe94a3c49d08f7a33231bbcc510c423dfe36440c191dc094e49797174b8a`.
- Four-column all-row join: `actual-image-curvature-fourform-grade22-q1-four-column-join.json`, SHA `690606a4d879f2baca357e8948b325b4c43f21b8f44056047723c2d75a39309d`.
- Common-parameter selector and independent replay: `...grade22-common-parameter-selector-preflight.json`, SHA `86a7f5eed17aed7ec586da5a8a96e3b127da60929669214aaaf5a89fc884eae4`; `...grade22-common-parameter-independent-audit.json`, SHA `19fcd88e06e7909ecbe33f4f580799d6a257d1292ddc57b2e33b33ce0ac2fcde`.
- Typed N1 correction exclusion and independent replay: `...grade22-h1-type768-nold-rank.json`, SHA `603acb597b47a791ea4a43670c736e0960cca2804b10cb55d6c9d8bdbc4b5aad`; `...grade22-h1-type768-nold-independent-audit.json`, SHA `487fdfa81bdcf7d8b226f84e20df4d6b746b69e640dcd10c156155bb70e71726`.

**Next stopping problem.** Do not continue blind grade escalation. The finite `C[p²]` generator bound for the complete four-form source Hom is being sealed separately. It will bound primitive source channels, but a complete selector theorem still needs exact graded relation and constrained-image matrices over that ring.
