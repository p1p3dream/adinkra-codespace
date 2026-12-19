# Anchor the metric insertion to the geometric gauge scalar before testing the coupling

The [candidate action calculation](p05_omega_first_fermion-20261202.md) fixes its native first-order coefficients to half the vector kinetic normalization and passes the ordinary non-collinear relative-arrow test. Its absolute induced gaugino response is not fixed by equal kinetic norms. Here is a stronger input than a norm: a signed zero-tilt supersymmetry descendant of the actual gauge scalar.

In the same projected charge basis as the [slice calculation](six-hyper-and-first-transverse-coupling-20261202.md), let D1=(Q0−iQ3)/16 and D2=(Q1+iQ2)/16. These are on-shell annihilation operators at the specified momentum, not covariant spinor derivatives. With b7=e7∧omega, b8=e8∧omega, A=−b7+i b8, the authenticated ordinary 128|128 wave arrays give
```
8 D2 D1 b7 = H,      8 D2 D1 b8 = i H,      4 D2 D1 A = −H.
```
The rightmost charge acts first. The new checker uses the physical BF and six_FB/6 arrows and checks all 128 boson coordinates. Exchanging the two charges gives −H instead of H. No target Q4 derivative, mixing coefficient, or output fermion was an input. [Receipt](six-charge-anchor-20261202.json); replay with python3 scripts/offshell11/p05_six_charge_anchor.py.

**Consequence for the comparison:** if T intertwines the common slice charges on physical states and identifies the unit b7 with the native singlet b, it must send H to 8 D2(native) D1(native) b, evaluated on the free slice. Thus the triplet cannot be rotated independently while keeping both b and the specified charges fixed. This does not by itself identify the native charge basis or its Wess-Zumino components. Derive the two native actions on b in that shared frame; use the independently anchored vector sector for the outgoing gaugino, and only then compare the induced Q4 curvature after eliminating the auxiliary. If a residual frame freedom survives, it must preserve these descendant identities as well as the kinetic and gauge data. No claim about the literal off-shell H-to-vector arrow follows.
