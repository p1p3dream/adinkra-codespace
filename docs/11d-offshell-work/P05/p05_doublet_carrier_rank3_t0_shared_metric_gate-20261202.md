# P05: Root-free metric elimination and the actual partner test at \(s=1,t=0\)

For a fixed visible factor on an original rank-one side with zero restricted core, the sole candidate inverse metric is obtained by **one compensated three-column compression**, without a generalized-root solve. The same matrix is then applied to the actual opposite tensor. The mixed \((0,1),(1,0)\) zero-core strata are already excluded geometrically; the gate is available for the remaining \((1,1)\) strata.

Choose a nonzero row \(\ell\) of the actual mismatch \(L\) and a nonzero entry at channel \(a\), source index \(r\). Since \(L\) has rank one, \(\ker\ell=\ker L\). Choose another channel \(b\) and put \(q=\ell_b/\ell_{ar}\). With \(E_b\) the injection of the three source coordinates into channel \(b\), define \(R=E_b-e_{ar}q\). Then \(LR=0\) and \(R\) has rank three. Let \(F=R^\dagger V^\dagger S_0^{-1}V R\). The full zero-core restriction implies
\[
 F=\frac{X}{w_b}+\frac{X_{rr}}{w_a}q^\dagger q,\qquad
 X_{rr}=\frac{F_{rr}}{1/w_b+|q_r|^2/w_a},\qquad
 X=w_b\left(F-\frac{X_{rr}}{w_a}q^\dagger q\right),
 \quad w=(4,2,4).
\]
The only scalar denominator after the chosen nonzero graph pivot is strictly positive. Every projective line, including infinity, admits a nonzero pivot. The formula is rational in factor entries and their conjugates on each patch, even when a generalized-root representation would use algebraic expressions.

The executable gate takes an actual Gaussian-rational visible factor, selects an original rank-one side, recovers exactly one \(X\), and:
1. verifies that this \(X\) is nonsingular and that the **entire** restricted core on the selected side vanishes;
2. builds the literal partner mismatch and tests its restricted-core rank with the **same** \(X\), using cap \(4\) at original rank zero or \(2\) at rank one;
3. reports the actual square ranks and both projective line readouts. It does not claim cross compatibility or apply the t=0 readout to a t=2 side.

Clearing the nonzero patch denominators yields a shared-factor system with no independent metric variables. No literal surviving factor was supplied in this pass and no synthetic metric control was added.

[Exact gate](../../../scripts/offshell11/p05_doublet_carrier_rank3_t0_shared_metric_gate.py) · [Receipt](p05_doublet_carrier_rank3_t0_shared_metric_gate-20261202.json).
