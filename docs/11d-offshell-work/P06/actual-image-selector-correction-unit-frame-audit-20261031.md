# Null-selector correction frame audit

October 31, 2026. The saved geometric maps and right-Q targets use the archived unit Cl(32) Fock frame. Several correction scans instead built an 8+8 split tensor source and inserted `(active<<8)|radial` directly as a unit Fock state. That identification is false.

The independently sealed Spin rotor has integer numerator `H=I+Γ_zΓ_(v1+w1)`. Its formal radical columns include `H(r0)=g0−g16` and `H(r14)=g14+g30`, with a common factor `1/√2`. In the unit Fock module, `g16` creates state 32768 from vacuum, whereas split `prime_act(r0,0)=0`. More decisively, `Fhat·H(r14)` has coefficient `−1320` at each of the selected rows `54817→26898` and `27031→5739`, which the unrotated W1 scan called zero. These are generator/frame countercanaries. Split `prime_act` also includes a radial-parity twist, so the rotated `r14` is not yet a certified correction-source witness.

The exact split vacuum inside the unit Fock module is `0xff00`; all 16 formal annihilators kill it. The eight disjoint creator-pair transition matrices each have determinant `−16`, giving a sparse invertible split-to-unit basis over rational coefficients. This is the correct starting point for transporting the full Morita correction operator, including its right spectator. A source vector must be tested with the archived M/N/Fhat operators only after the operator and state frames have been matched. Native split-frame M/N calculations require a separate covariance audit and should not be conflated with the invalid direct unit-Fock insertion.

The native split constraint basis uses `U_phys(A,R)=(-1)^(|R|(|R|+1)/2) U_raw(A,R)`, where `U_raw` applies the split creator word to `0xff00`. With formal annihilator columns `H/2` and creator columns `H`, this intertwines the native action in which radical generators carry `(-1)^|A|` and active generators carry no radial sign. The exact audit checks 2,048 native single-generator actions. The earlier `U_cd=(-1)^(|A||R|)U_phys` intertwines a different tensor convention and must not be used in native M/N-to-Fhat joins. Previous U_cd-based Fhat overlap receipts are rejected; the displayed mixed-frame 324 N_old rows are also invalid as a constrained-source test. This does not settle the full constrained correction module or selector.

**Valid:** finite source-Hom/Koszul counts, GPU strict regular-G4 source ranks, common-parameter source jets, and geometric `Fhat·T·r` target coefficients and determinants. **Withdrawn pending adapter:** grade22 full-N1 zero-row selector repair, grade18 full-W1/W3 zero-row selector obstruction, and unrotated Fhat comparisons for the omitted left16 correction probes. No full physical-selector verdict follows.

Reproducible countercanary: `actual-image-selector-unit-fock-adapter-countercanary.json` SHA `4fafa1184eea9eb15f712343face96d871ae1eb6a32a0556411245f827c3e724`.

Native physical adapter audit: `actual-image-selector-split-to-unit-physical-adapter-audit.json` SHA `54ee128c5434716677a03eabcf0015715a2a3bed0cf38564109d7ff0a7848063`. The prior U_cd receipt SHA `3463928b...` remains a different-convention diagnostic, not the physical join.

A native-frame, arbitrary-source N1 counterexample is sealed: `X=|active55⟩⟨active181|⊗prime_r8` gives exact unit row `54817→26898 = +165/4` under U_phys. This disproves the old full-unconstrained zero-row assertion. However, `X` fails native split N_old at dual column 7 (24 nonzero rows), so it is not an admissible cancellation. Receipt `actual-image-selector-grade22-full-n1-physical-row-witness.json` SHA `f26487afce15337a3560f57e332d4ed4c2abefeb685d8b73e887261431d0c5a6`. The former U_cd row with sign `−165/4` is rejected.

The former U_cd independent row replay is historical only. A native-frame independent replay is pending.
