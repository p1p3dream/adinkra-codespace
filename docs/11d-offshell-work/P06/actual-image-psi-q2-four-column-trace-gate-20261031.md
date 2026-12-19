# Minimal q2 transverse trace gate

The homogeneous source grade is 17. Through two momenta the complete source Hom family has fourteen columns: three at q0, four at q1, and seven at q2. The seven gauge-active columns have an exact two-dimensional joint `Fhat120`, `M_sigma`, `N_old` kernel at `p=z` for either source branch and both Spin(10) gauge chiralities. The other seven columns vanish on pure gauge. Thus the **Ward-admissible candidate family has dimension nine**, before transverse source tests: two active kernel lines, three q1 gauge-inert maps, and four q2 gauge-inert maps. A gauge-highest kernel is not yet a global Ward or source identity.

The transverse old gravitino quotient at nonnull `p=z` is `16+ ⊕ 16− ⊕ 144+ ⊕ 144−`. Only four of the nine candidate maps can act on either trace `16`:

1. The two exact gauge-active kernel combinations, with their recorded seven-column coefficients.
2. The q1 alternating `00001` map, represented by the theta19 `L9` spinor source on trace input.
3. The q2 gauge-inert `00001` map, represented by the theta21 `L10` spinor source on trace input.

The other five maps target q1 `01001` twice, q2 `01001` once, and q2 `11001` twice. Their doubled B5 orthogonal highest weights are respectively `(3,3,1,1,1)` and `(5,3,1,1,1)`. A transverse Spin(10) trace spinor has doubled D5 highest weight `(1,1,1,1,±1)`. The B5-to-D5 interlacing requirement `λ1≥μ1≥λ2` fails because `μ1=1<λ2=3`. Consequently all five omitted maps vanish on the **entire** trace `16+ ⊕ 16−`, independently of Clebsch normalization.

The smallest decisive test therefore streams the same four source columns on both transverse trace highest vectors at `p=z`, checking exact `M_+`, `M_-`, `N_old`, and `Fhat120` rows. The first representative is the saved `Tperp0` with nonzero vector-spinor coordinates `(v5,e1):-2`, `(v4,e2):2`, `(v3,e4):-2`, `(v2,e8):2`, `(v1,e16):-2`; the opposite chirality uses `Tperp1` with `(v−5,e0):-2`, `(v4,e3):2`, `(v3,e5):-2`, `(v2,e9):2`, `(v1,e17):-2`. Relative normalization of all four columns must be fixed at the field level before combining them. In particular, the q1 theta19 field-to-D sign is negative and the q0/q2 signs are positive.

For each branch, solve the combined exact source-constraint kernel on these rows, retaining the full candidate span. If every source-compliant trace combination has zero `Fhat120` image on both `16` chiralities, the full 320-dimensional nonnull gravitino cannot be retained within this q≤2 family. A surviving nonzero trace image requires extending the test to both `144` highest vectors and all nine Ward-admissible columns. The prior nonzero `M_sigma/N_old` minor between the two standalone `L9` and `L10` trace sources does not preclude cancellation by the new active-kernel columns.

This finite gate does not establish a generic-null physical 128, a full 32-charge chain map, or an unrestricted irreducibility theorem.

## Exact trace-to-gauge source normalizations

These factors refer to the archived gauge-column payloads, not to unnormalized abstract representation vectors. Let `G` be the saved gamma-traceless `10001` highest vector with coefficient `5` on `z⊗e0`. Then

```
z⊗e0 = (2/11)G + (1/11)T,
Tperp0 = T − z⊗e0 = 10 z⊗e0 − 2G.
```

The `10001` projector gives `P10001(z⊗e0)=(2/11)G` and therefore `P10001(Tperp0)=10(2/11)G−2G=−(2/11)G`. Its trace-to-gauge ratio is **−1**, not −11. The two q0 spinor copies factor through gamma trace; `Γ·G=0` gives their ratio **+10**. Thus the q0 factors on `16+`, in the archived column order, are `[-1,10,10]`.

For q2 `30001`, write `h(x)=(z·x)^2 ψ(x)` for a transverse vector-spinor, so `z·ψ=0`. The monogenic projector has

```
D²h=2z²ψ(x),       D³h=2z² Γ·ψ,
(P30001 h)(z)=−(4/65)(z²)² Γ(z)Γ·ψ.
```

For `Tperp0`, `Γ(z)Γ·Tperp0=10z²e0`. The pure-gauge projection evaluates to `(8/13)(z²)³e0` at `x=z`, so the ratio is **−1**. This one coordinate fixes the entire highest vector because the B5 `30001` restricts with one D5 spinor `16+`. The same scalar applies to both theta21 source copies.

The archived opposite representative is `Tperp1=w5 Tperp0`, while `w5(z)=−z` and the normalized opposite pure gauge is `−w5` of the first. Hence the opposite q0 factors are `[+1,−10,−10]` and each q2 `30001` trace-to-gauge factor is **+1**. The q1 symmetric and q2 gauge-active spinor channels factor through `p·ψ` and vanish on both transverse traces. The q1 theta19 and q2 theta21 field-to-D reversal signs are respectively `−1` and `+1`, already included when comparing source payloads.

As a source-coordinate canary, the first theta21 `30001` copy has archived gauge coefficient `−416` at mask `67108696` on `16+` and `−416` at mask `67108760` on `16−`. The predicted trace coefficients are respectively `+416` and `−416`. The gauge payload hashes are `79d5dede48a4e586f593e934b99faf8431cf8fd5130c086d78373f63b59c82a2` and `d91adcb382c3e5c1c1c633567280018212d76fdfd78e79196910585a1f7f6560`. These coordinate values are a normalization witness, not a substitute for full-row source membership.

## Subsequent 144 Clebsch check

The positive B5 root operator `E_e1=[E1,[E2,[E3,[E4,E5]]]]`, with the saved Chevalley step normalization, sends the abstract gauge monomial `z³e_s` to `6z²v1e_s` for either chirality `s=0,1`. It annihilates both highest spinors. Equivariance of `P30001` therefore gives

```
K_i P30001(z²v1e_s) = E_e1(raw gauge payload_{i,s}) / 4680,
```

because each archived raw theta21 gauge payload is `780 K_i P30001(z³e_s)`. On the primitive abstract highest `Y+`, `E_e1Y+` has eleven terms and coefficient `39` at `z²v1e0`, so the projected polynomial coefficient is `(4/195)·39=4/5`, an independent normalization canary. Applying the same nested source step to archived copy 1 gives 63,886 terms on each chirality. The first nonzero source coordinates are mask `58720216` with coefficient `−1664` for `144+`, and mask `58720232` with coefficient `+832` for `144−`; their doubled weights are `(3,1,1,1,±1)`, and all five D5 highest raising checks vanish. The division by 4680 is essential if these sources are combined with the gauge-normalized seven-column coefficients; it may instead be cleared across the whole 144 test row.
