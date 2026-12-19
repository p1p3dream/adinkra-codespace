# Three exact spinor couplings for the next auxiliary layer

September 13, 2026. Positive necessary-condition construction.

**Architecture scope:** the underlying copy/Z laws split into two factors.
These syzygies remain valid operator data, but extending the separate
l,V factor alone does not repair the physical sector. See
`constrained-construction-copy-z-constant-splitting-audit-20260913.md`.

## Result and exact coefficients

The frozen 17-column homogeneous equation S(l,c)=0 has exact rank 14
and a three-dimensional rational kernel. Every kernel vector uses only
the L1-adjoint channel of its form copy. In the row order of the existing
1255 seed, the three exported vectors have the following integer entries:

| X' form copy | C0 | C1 | C2 |
| --- | ---: | ---: | ---: |
| scalar, L1 | 5 | -5 | -10 |
| vector, L1 | -5 | -1 | 4 |
| vector, L2 | 0 | 6 | -9 |
| two-form, L1 | -1 | 1 | 1 |
| two-form, L2 | 0 | -6 | -5 |
| three-form, L1 | 1 | 0 | 0 |
| three-form, L2 | 0 | -1 | -2 |
| four-form, L2 | 0 | 1 | 0 |
| five-form, L2 | 0 | 0 | 1 |

Every unlisted L2-adjoint coefficient is zero. The copy label in this
table identifies the fixed outgoing l injection; the incoming coupling
is always the L1 adjoint, including on copies labelled L2.

## Actual source is only a spinor

Let Theta(eta)=Gamma^a eta_a be the gamma trace of the new, unconstrained
352-coordinate vector-spinor. The pinned invariant pairing satisfies
Gamma_a^T C=-C Gamma_a. Therefore the L1 adjoint used by the producer
factors exactly as

```
c_beta[I](eta)
 = eta(I) sum_a eta(a) (Gamma_a Gamma^I e_beta)^T C eta_a
 = -eta(I) (Gamma^I e_beta)^T C Theta(eta).
```

Define Phi_beta,I(chi) to be the last expression with Theta(eta)=chi.
Each column of the table now defines a constant map Cj_beta from one
ordinary spinor of dimension 32 into X'. The map Theta is surjective,
with polynomial constant section eta_a=Gamma_a chi/11. Hence the full
352-coordinate identity proved by the device implies the strict identity

```
l_alpha Cj_beta + l_beta Cj_alpha = 0, j=0,1,2,
```

on the spinor itself. No momentum, field equation, gauge quotient or
inverse differential operator is needed.

The three kernels exhaust the tested 17-channel span. Thus this span
contains no nonzero coupling on the gamma-traceless 320 part of a new
vector-spinor. This is a statement about the frozen span, not all possible
new tensor-spinor representations or derivative-dependent maps.

## How these couplings enter the construction

New spinors have engineering dimension 3/2. Each Cj may be used in the
Y1 -> X' and Y1 -> Z constant blocks independently. The mixed old/new
fermionic conditions S(l,c)=S(l,d)=0 then hold automatically. This is
an explicit next coupling, rather than a dimension count.

The reverse blocks into Y1 are still unknown: they have derivative
degree two on B0 and degree one on X',Z. Their products must cancel the
appropriate remaining bosonic residuals and satisfy every new fermionic
block. Three spinor copies provide only 96 fermion coordinates and are
not an auxiliary completion. The generic 32-supercharge size bound and
all ordinary-scalar source embedding obligations remain in force.

There is also a separate height obstruction that these couplings do not
address. At engineering dimension 3/2, a new fermion cannot map locally
into B0 of dimension zero. Consequently it cannot change the existing
B0 <- Z residual S(b,l). Fixing that nonzero block requires additional
lower-height fermions, changed existing couplings, or a different
construction architecture. Merely iterating higher-height auxiliaries
cannot close the frozen copy/Z presentation.

## Receipts

Complete checks: 380633088 relation entries, zero failures.
Independent sampled int64 products: 557056, zero failures.
Three-prime coefficient minors and the complete rational kernel agree.

All four modes have identical report and binary payload:
normal 0.586s, memcheck 4.879s, synccheck 3.605s, replay 0.544s.

Both-host seal:
`results/constrained_construction_syzygy17_v1/sealed_report.json`

SHA256:
`bcaa69e74523ee696f9308c50fab0af237514d03f4a7849242b08762f9332c11`

All 24 input/artifact records were hash-verified after local retrieval.
The three rational vectors use denominator one and are retained in the
sealed device payload, not recomputed by host arithmetic.
