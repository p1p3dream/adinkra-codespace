# Theta-22 two-derivative four-form comparison

September 12, 2026.

## Status and scope

The complete determining sector passes 8,111,040 stored-support
coefficients on all 1,544,400 radical-degree-two sources, with zero
residuals. The independent 1,024-source frozen check, full memcheck,
synccheck, and two byte-identical ordinary replays all pass. The ordinary
pair took 1.668 seconds including file IO. Final receipts live in
`results/scalar_theta22_fourform_v1`; retrieval integrity is recorded
separately by the session auditor.

Together with the theta-22 Weyl result, this extends the fixed
comparison through theta22 at common dressing degree two.
Theta21 through theta14 remain open. The
all-level bound remains 2 <= d_min <= 16. Off-shell irreducibility
and other parent classes are not conclusions of this calculation.

## Operators and normalization

Use the seven primitive theta-23 fermionic operators A0,...,A6 and set

```
Gi = Alt10(Q_G Ai) / 12.
```

These are degree-four covariant operators. The constant twelve
normalizes the stored determining coordinates, not a separately
claimed primitive gcd of every ambient tensor component.

For exterior source derivations on Lambda^10 S, use

```
E_e = D(Gamma_lower_e) D(slash p),
L_e = sum_(a<b) eta_aa eta_bb
      D(sum_q p^q Gamma_lower_(e q a b)) D(Gamma_lower_(a b)).
```

Let B_L=sum l_i Gi and B_EE=sum u_i Gi, with

| i | l_i | u_i |
|---|---:|---:|
| 0 | -320979107718211356 | 84225808396064902 |
| 1 | -1519047102804536646 | 409748566020187919 |
| 2 | -15562292056381037250 | 4180138986658194405 |
| 3 | 21481005140273062800 | -5761374900217067592 |
| 4 | -254549777333604480 | 426618582762935232 |
| 5 | 767020138271160480 | -2412031596054455952 |
| 6 | 0 | 189210225896850816 |

The fixed identity is

```
R_fe = p_f B_L L_e + B_EE E_e E_f,
R_fe | C = 1130436456507187200 p_f p_e T,
T = 3 F_C,G,
F2 = SymTr0(R) / (3 * 1130436456507187200).
```

Composition acts right to left. The independent target comes from
eight active omissions of the preceding target (3/8) F_C. No momentum
inverse or derivative Cartan projector occurs in this formula.

## Why this finite check is exhaustive

A k=10 source with r radical factors has boost weight r-5. The
operator degree is six, so its image has weight r+1. The maximum in
V tensor V tensor Lambda^4 V is three. All r>=3 inputs therefore
vanish. At r=2 both derivative indices are the positive null direction,
and the four-form is that null vector wedged with a transverse
three-form. Its 84 determining coordinates are G_(0ijk), with
2<=i<j<k<=10. Checking every source and all these coordinates proves
the constrained fibre identity. Lorentz covariance then proves it
on the punctured null cone, as in the general support lemma.

The TH22TOP1 cache stores all r<=2 inputs, checked inverse maps, and
all required source-key buckets. The gamma-mask omissions are exact
structural zeros. Intermediate inputs outside this prefix contribute
zero by the boost bound, including for the cached composite B_EE E0.

## Arithmetic and negative controls

The target mutation detects 6,917,568 residuals. Removing the one-body
part of L detects 7,971,264. Independent controls compare 64,100 E
entries with sorted exterior actions and 641 compressed L sums with
the direct 55*10*10-term formula; 619 one-body mutations are nonzero.

Two fixed coefficients exceed signed 64-bit range. They are stored
in the TH22FW12 signed-128-bit frozen payload and never narrowed.
The B_L and B_EE precombinations need 76 and 74 bits respectively.
The final verifier uses signed 128-bit arithmetic throughout and gates
all coefficient magnitudes below 2^70. With seven signed-32-bit seeds,
100 E terms of size at most two, and 730 L terms of size at most 220,
the final absolute sum is below 2^124. This includes the cached double
source action and the independent direct control.

The initial normalization attempts correctly stopped at 64-bit limits.
A reordered basis gave consistent modular rank 13. Widening the
normalization and primitive coefficient storage allowed exact residual
verification without changing the mathematical candidate class.
The final exhaustive verifier loads fixed coefficients and never fits.

All mathematical arithmetic runs on the GPU. Host IO, compilation,
process management, and hashing are not GPU work.
