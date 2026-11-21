# Homogeneous grade-20 regular-curvature selector obstruction

> **STATUS: original correction argument withdrawn; replacement scoped obstruction independently sealed.** The argument below omitted the Spin9-active third Morita dual spectator. A new complete ambient (N=0,N=2) row calculation, with corrected physical44 normalization and independent replay, excludes this homogeneous grade-20 strict regular-G4 constrained family at the first selector equation. See [the replacement proof](actual-image-curvature-fourform-grade20-complete-ambient-selector-obstruction-20261031.md). Do not cite the first-two-factor argument below as the proof.


This result concerns polynomial four-form parameter maps of graded source degree 20 that descend through the old curvature operator `P_G=epsilon_p iota_p`. It does not concern every parent construction or every source grade.

The complete exact Lorentz Hom inventory has 13 columns. The regular relation is `ker P_G=ker i_p` over the polynomial/DVR source, not the larger pointwise null kernel. Six channels descend: four explicit `P_G`-composition channels, the `q=1, theta22` channel through `i_p A`, and the `q=3, theta26` type-20100 channel. The latter excludes the transverse Spin(10) 210 from its restriction; its physical longitudinal projection has a nonzero invariant pairing of `+9`. These facts are bound by the corrected regular-relation and q3 field-pairing receipts.

At unit nonnull momentum, all six typed sources were evaluated against the complete `M_+`, `M_-`, and `N_old` rows. The q1 and q3 streams each passed normal, replay, memcheck, and synccheck modes with identical bytes and no sanitizer errors. In column order `(q2 theta24, q3 theta26, q4 theta28, q5 theta30, q1 theta22, q3 theta26 type20100)`, the exact constrained-source matrix has rank 3 and kernel basis

`K0=(-3,-10,24,154,0,0)`,

`K1=(43,-62,52,0,22,0)`,

`K2=(-351,-1368,234,0,0,440)`.

The three Fhat image maps are independent. Their supports have 548, 548, and 2,276 cells, and a displayed 3-by-3 minor is `12099182156442501120000`. Exact all-row cancellation and the image minor were independently replayed. The source and image result is polynomial-global by equivariance, the common grading, and density of the nonnull locus.

The physical-null selector is tested on **one common parameter** `A'=w1∧B`, `B=v2∧v3∧v4`, `p(s)=v1+s w1`, `p²=s`. Here

`i_p A'=B/2`, `P_G A'=p∧B/2`.

Thus the four composition channels evaluate to half the archived grade-24 source on `p∧B`. The q1 theta22 channel begins at split weight `h=5` and cannot affect `h=3`. The q3 type-20100 source satisfies `S_q3(p∧B)=2s S_q3(A')` by regular relation descent. Exact inverse Spin-rotor transport of its 1,118-term unit source gives split radical occupancies `N=1,3,5` with supports `320,1186,320`; dividing by `2s` places them at `h=1,5,9` on `A'`.

With the cyclic action order `F·T·r`, the q3 `h=1` block has a type-768 right-charge target cell `686400` in its chosen source normalization. The `K2` coefficient 440 makes that cell `302016000`. Neither `K0` nor `K1` contributes at `h=1`, and the only regular correction degree there is `N=0`. The earlier claim that this correction has no total type 768 omitted the third Morita spectator. Whether `K2` can be cancelled is open.

For the remaining `K0,K1` span, two Fock-input target rows at `h=3` have determinant `-7461169790976000`. The two tested reduced `N=2` type-768 correction copies are `N_old`-injective, but this does not classify the complete triple-factor correction module. Whether these rows admit constrained selector preimages is open.

**Current conclusion.** The complete homogeneous grade-20 regular-curvature six-channel source and its right-Q target rows are exact. The selector verdict is **withdrawn** pending complete triple-factor correction analysis. No nonexistence or irreducibility theorem follows.

The earlier q1 and q3 h3 receipts used `A=p∧B` but omitted `P_G(p∧B)=s(p∧B)` on composition channels. They are explicitly marked rejected. Their raw PBW arithmetic is not selector evidence. The corrected common-parameter producer is `actual-image-curvature-fourform-grade20-common-parameter-selector.json`; its independent audit is `actual-image-curvature-fourform-grade20-common-parameter-independent-audit.json`.
