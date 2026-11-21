# Theta 24 one-derivative Weyl obstruction

September 12, 2026.

## Statement

Within the fixed scalar constrained-comparison contract there is no
one-derivative polynomial ambient Weyl extension. The obstruction is
already complete in the 7,150-dimensional Cartan target sector.
It does not exclude two derivatives, a changed source or target, or
other off-shell formulations. The all-level bound remains 2 <= d_min <= 16.

## Covariant family

Let A0 through A4 be the primitive theta-25 fermionic operators in the
sealed TH25BAS4 export. Define Wi = P540 Alt8(Q_R Ai), i=0,...,4,
without subsequent primitive-column division; P540 is 540 times the
Weyl projector. These operators have momentum degree four.
For the induced exterior derivation D on Lambda^8 S, use

```
E_e = D(Gamma_lower_e) D(slash(p)),
L_e = sum_(a<b) eta_aa eta_bb
      D(sum_q p^q Gamma_lower_(e q a b)) D(Gamma_lower_(a b)).
```

The fifteen degree-five candidates are p_e Wi, Wi E_e, and Wi L_e.
All compose right to left. The compressed L implementation includes
both the one-body and two-body terms; it is not the pair term alone.

## Complete sector and finite witness

Twice the mixed Casimir T on V tensor Weyl has eigenvalues -4, 4, 20.
Apply P192 = T^2 - 24T + 80 = 192 Pi_7150 to each candidate.
The independently constructed constrained target is T24=(9/2) F_C,W;
its differentiated projection is checked to equal 192 p_e T24.

The exact character inventory gives six ambient channels in this
sector. Evaluating the fifteen covariant candidates gives ambient rank
six and restricted rank six, so their sector spans the entire class.
Adjoining the required target raises the rank to seven. All three
modular primes agree. The witness uses 256 deterministic source inputs,
247 of which are constrained. A finite evaluation suffices for this
negative conclusion; it is not described as a global identity replay.

An independently expanded 7-by-7 minor has determinant
109547818 modulo 1000000007. The expansion sums all 5,040 permutations.
Replacing the final column by a duplicate of the first gives zero.
A nonzero minor modulo a prime proves a nonzero integer minor, hence
rank at least seven in characteristic zero. Combined with the
six-dimensional character upper bound this excludes the target.

## Arithmetic and receipts

Normalized entries are reduced modulo each prime, not clipped to an
assumed magnitude. Products, modular reductions, and accumulated Gram
sums are bounded below signed-64-bit overflow. Projection accumulators
have explicit range gates. The device also checks the source basis,
source action, and mixed tensor construction.

`results/scalar_theta24_dressed_obstruction_v1/report.json` records
memcheck and synccheck on the complete finite witness plus two
byte-identical ordinary replays. Every launched kernel is checked to
use zero static shared memory, and none uses dynamic shared memory.
The payload header is TH24OBS1. The retrieval audit is separate.

This proof leaves the degree-two Weyl identity to its own global
certificate. A successful finite sample is not that certificate.
