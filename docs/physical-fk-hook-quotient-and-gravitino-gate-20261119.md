# Physical F/K: higher four-form hook quotient and leading gravitino gate

Date: 19 November 2026. Scope: the same matched relative dual-spinor vector gauge trial as the [weight-five solve](physical-fk-weight5-fourform-vector-gauge-kernel-20261119.md). The target is the frozen physical F/K checklist; neither result below completes it.

## The four higher-band curvatures split as three hook descendants plus one class

The actual (D^2 X_{[2]}) and (D^2 X_{[5]}) coefficient maps were composed with the complete trace and exterior projectors. The GPU found **three** independent leading (D^3 H) symbols with two modular rank controls. There is one (X_{[2]}) channel and there are two (X_{[5]}) channels, one using a rank-seven Clifford word to realize the dual contraction. Independence of momentum-free potentials survives the curvature map (qwedge); a nonzero such potential cannot be an exact polynomial (qwedge B_2).

The independent Hom inventory bounded the hook span by three. The earlier gauge kernel, modulo its single exact-potential line, has four dimensions and a nonzero scale-coordinate functional. Its (H)-only part therefore has dimension three. Since both hooks annihilate the vector trial, these constructed descendants fill the **entire (H)-only part**. In the existing order of the three (H)-only survivor representatives, the exact change-of-basis matrix for the projector-cleared hook contractions is

```text
 [   81/2    7/2   -13 ]
 [  63/10  -1/10  -3/5 ]
 [ -612/5   39/5 -31/5 ]
```

Neither a lower-order (H)-only ambiguity nor an exact-potential term changes this curvature equality: the leading symbols of the three (H)-only curvature classes are independent. One class remains modulo the hooks, represented by the fourth survivor from the previous solve. It depends on the independent scale field. This is a precise classification of the higher band, not a claim that this class is the physical four-form.

## The fixed Eq. (25) gravitino fails the same vector gauge trial

The leading (p_0 D^3) coefficient in the (01) gravitino curl was evaluated on all eleven vector inputs, all 32 output spinor components and all 4,960 descending exterior triples: **1,745,920 rows**. This uses the fixed holonomy projections and the Eq. (25) fermionic frame. The scalar gauge variation cannot affect the tested terms: it brings an explicit momentum and yields at most (p^2 D) in the curl.

The complete homogeneous equivariant two-form compensator inventory has two lines: one from (D^2Xi), one from (pwedgeXi). Only the first can affect (p_0 D^3). An uncancelable coefficient occurs on (Xi^8), output spinor 7 and descending (D_{23}D_3D_0). The Eq. (25) curl coefficient in the tested normalization is **(239/704)**, while the derivative two-form compensator contributes zero there. Thus no combination of the two available compensators repairs this fixed gravitino extraction in the tested vector trial. It is not a no-go for another source gauge map or another gravitino extraction. Three device entries, including the uncancelable one, agree with an independent exact raw trace/exterior calculation.

## What stays open

Metric and hook descent do not make the matched vector trial a full physical (K). It does not preserve the leading candidate four-form or the fixed Eq. (25) gravitino. The four higher curvatures cannot repair a leading-weight failure, and after the hook quotient only one higher curvature direction is new. The next finite gravitino gate is the full weight-two local extraction space with **ten** maps: seven (D^2 H), two (pH) and one (DPsi). Its gauge kernel and physical normalization remain to be determined.

Both GPU results repeated byte-for-byte under ordinary replay, memcheck, racecheck and synccheck with zero reported issues. The hook check rejects an exterior-projector sign mutation. The [exact receipt](../results/fk_eq40_20261031/weight5-hookdesc-and-eq25-gravlead.json) has SHA-256 `30c733ab04d00ddbd4b104767b89028ad4f325b126e7c14ba2ec36bb2a7339f8`. Verify with `python3 scripts/fk/seal_weight5_hookdesc_eq25_gate.py`.
