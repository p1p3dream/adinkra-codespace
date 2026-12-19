# Next closure block after the mixed P04 witness

The six-irrep, nine-copy bosonic auxiliary \(A\) has dimension 2,386. Its
constant map \(X_\alpha:F_{\rm old}\to A\) and momentum-linear map
\(Y_\alpha:A\to F_{\rm old}\) cancel the frozen old-fermion closure defect
modulo the fixed gauge lifts. This is **not** closure on \(A\).

At a nonnull reference momentum \(p=e_0\), the exact archived charge matrix
\(C\Gamma_0\) is symmetric and an invertible 32-by-32 signed permutation;
its \((0,0)\) entry is \(+1\). Thus one supercharge direction has
\(Q_0^2=cI\) with \(c\ne0\) on any honest module, or on a Q-stable gauge
quotient if closure is gauge-valued. In particular \(Q_0:A\to F\) must be
injective there. If the only fermions are the old vector-spinor
\(F_{\rm old}=V\otimes S\) of dimension 352, the \(A\)-to-\(A\) block
\(X_0Y_0\) has rank at most 352, strictly below 2,386. It cannot be a
nonzero scalar identity on unconstrained \(A\).

Therefore new fermionic directions are necessary unless the auxiliary bosons
are themselves constrained or gauged away:

| Assumptions | Necessary new fermions |
| --- | ---: |
| Auxiliary injection, raw old fermions 352 | at least 2,034 raw directions |
| Auxiliary injection, fixed gravitino gauge quotient 320 | at least 2,066 classes |
| Entire old-plus-new field quotient, old bosons \(66+165-11-45=175\), old fermions \(352-32=320\) | at least 2,241 classes |
| Exact raw closure with old bosons 231 and fermions 352 | at least 2,265 raw directions |

The final two rows use equality of bosonic and fermionic dimensions under an
invertible odd \(Q_0\), not merely injection of \(A\). The old bosonic gauge
ranks are 11 for \(p_{(\mu}\xi_{\nu)}\) and 45 for
\(p\wedge\Lambda^2V\) at nonnull \(p\). The quotient rows require the
fixed gauge spaces to be Q-stable. New auxiliary gauge generators, algebraic
constraints, or an enlarged old fermion sector alter the numerical bounds.

**These rank and parity bounds are much weaker than the already established
strict full-32-charge Clifford-size gate.** At generic nonnull momentum, a
finite strict module for all 32 nondegenerate charges has each parity
dimension divisible by 32,768. The retained old-plus-new bosonic quotient here
has only \(175+2386=2561\) classes. If it is to remain an independent part of
such a finite strict quotient, an extension needs at least
\(32768-2561=30207\) **additional bosonic** classes and
\(32768-320=32448\) new fermionic classes at the first allowed size.
Adding only 2,241 fermions does not suffice, and adding fermions alone cannot
repair the bosonic divisibility failure. This stronger statement assumes the
same finite strict, nonnull, Q-stable gauge-quotient category as the archived
P03 theorem. Null/on-shell, constrained, derived, infinite, or altered
quotient constructions require separate analysis.

The immediate algebraic extension is a fermionic module \(W\) with typed maps
\(U_\alpha:A\to W\) and \(V_\alpha:W\to A\), whose engineering degrees sum
to one. In a minimal adjacent-grade convention, \(\deg U=0\) and
\(\deg V=1\). The next exact gate is not another P04 old-old fit: it is the
\(A\)-to-\(A\) anticommutator

\[
X_{(\alpha}Y_{\beta)}+V_{(\alpha}U_{\beta)}
 = (C\Gamma\cdot p)_{\alpha\beta}I_A
 \pmod{\text{specified auxiliary gauge}}.
\]

It must be checked simultaneously with the mixed old-boson to auxiliary and
auxiliary to old-boson blocks. A falsifiable first screen for any proposed
\(W\) is the rank of the displayed equation at \(p=e_0,\alpha=\beta=0\),
after its exact auxiliary-gauge quotient has been specified. If the fermionic
target dimension is below the corresponding bound, reject the proposal
before building full Clebsch maps. Passing the rank screen is necessary, not
sufficient for all 528 charge channels or Lorentz covariance.

The minimal auxiliary gauge candidate is
\(K_A(p)=\operatorname{span}_{\beta}\operatorname{im}(X_\beta K_\psi(p))\).
At \(p=e_0\) it has rank 352. Its image under the displayed \(Y_\alpha\)
projects onto **all 320** fixed old gravitino gauge classes, by a 320-pivot
exact modular witness at each of two primes. Therefore \(K_A\) is not
Q-stable using only the fixed old fermionic gauge. A new fermionic gauge graph
may absorb the image without killing the old classes, but its maps and
compatibility with all Q blocks have not been built. Alternatively, changing
the quotient or introducing equations changes the category. The unsymmetrized
adapter and rank receipts are
`results/direct_splitting_p04_aux_mixed_h3_20261031/y_gauge_receipt.json`
and `y_gauge_rank.json`. The independent dense-gamma/rank audit is
`results/direct_splitting_p04_aux_mixed_h3_20261031/y_gauge_independent_audit.json`
(SHA-256 `8d8830e4463142d42bd379d66838a84fb2d18e019e4d1df413b20f7b8dcbf6a3`).

The exact signed-permutation canary and bounds are in
`scripts/offshell11/p04_aux_mixed_size_gate.py` (SHA-256
`cef611a571b8b46ca5a0342e997f5deb0e8cc34450debf6aefaa93eaab3dc59b`)
and `results/direct_splitting_p04_aux_mixed_h3_20261031/size_gate.json`
(SHA-256
`3f89c9a88ac79eccf236be1afa493beddd7ec22b784f66f4e95c24175b12f022`).
The full-32 Clifford divisibility theorem is
`docs/11d-offshell-work/P03/category-audit.md`.
