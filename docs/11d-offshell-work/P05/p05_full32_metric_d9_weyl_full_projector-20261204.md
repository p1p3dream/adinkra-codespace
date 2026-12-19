# Full B5 Weyl projector: one-site preflight

**Blocked at factor 5 of 25 on the chosen transposed-site implementation.** No invariant coefficient was evaluated. This is a cost result, not a vanishing result, and does not rule out a different contraction.

## Projector and lattice

On the total weight-zero space use the Asherova, Smirnov and Tolstoy projector
$$
 \Pi=\prod_{\beta\text{ in normal order}}
 \sum_{j=0}^{8}
 \frac{$-1$^j (F_\beta)^j(E_\beta)^j}
 {j!\prod_{s=1}^j(\rho$H_\beta$+s)}.
$$
The [original factorization](https://geodesic.mathdoc.fr/item/TMF_1971_8_2_a9/) is also stated as Theorem 2.2 in the [relative projector paper](https://arxiv.org/pdf/1507.02587). The order comes from the length-25 reduced word obtained by concatenating $s_i\cdots s_5\cdots s_i$, for $i=1,\ldots,5$. The checker verifies that the resulting roots are precisely the positive roots, the word acts by $-1$, and each positive root sum lies between its two summands. The rightmost factor acts first on vectors; the transpose applies the recorded factor order, with $F^t$ before $E^t$ in each term.

Each factor returns to total weight zero. In packed coordinates $2\rho=(9,7,5,3,1)$; the long coroot uses half the signed sum of its two packed entries, and the short coroot uses its one packed entry. The checker verifies the coroot interval $[-8,8]$ separately on each tensor side, including the full symmetric square of bivectors, so the diagonal interval is $[-16,16]$ and powers beyond eight vanish on weight zero. All integer factors in the denominator are at most 17 and are units at 65521. The full projector sends zero weight to highest vectors of weight zero. In a finite-dimensional characteristic-zero representation these form precisely the trivial isotype. The projector fixes that isotype and agrees on zero weight with the characteristic-zero Casimir specification. This is not a product of unshifted simple-root singlet filters.

The lattice is the raw adapted monomial tensor lattice over the localization of the Gaussian integers at the prime above 65521 selected by the archived square root of $-1$. The adapted spin columns lift as products of the archived Cartan eigenprojector numerators. The vector columns lift from the analogous literal vector polynomials and are divided by the chosen nonzero pivot. Inverse frame matrices are unit-local because they are invertible at the chosen reduction. Simple roots use the actual Cartan components of Clifford bivectors, with normalization at a nonzero entry. Other signed roots come from commutators. Their opposite scalings use a unit entry of the commutator to give exactly $H_\beta$, since the commutator of opposite characteristic-zero root spaces is the coroot line. The vector root action comes from the same Clifford commutator, with the explicit factor $1/32$. The checker verifies root weights, all three rank-one identities on spin and vector, and preservation of the Lorentz form for all signed roots. Gamma, Bianchi and Ricci contractions are equivariant, so the ambient identity restricts to the admissible tensor. There is no division by a physical fit coefficient.

On `End(V)` the forward and transposed products each send all eleven diagonal units to $I/11$; the forward product also fixes $I$ and annihilates the nonzero weight-zero control `diag(1,-1,0,...,0)`. Thus both directions agree with the literal invariant projection on the entire small weight-zero space. The separate audit compares all 77,000 curvature columns with the forward action, checks the repeated-spin transpose factors, and binds the negative forward exterior sign in the site transpose. It does not replay the sparse full product.

## Bounded dry result

The only site was `(8298496, (21,23,23,16,1))`, on the original S1 lattice. The receipt binds the archived raw seed from the 61 verified packets by SHA-256, not the folded representative. No seed contraction or physical source read took place. The first four factors end at support sizes 2, 64, 820 and 5086. The fifth is the short root $(2,0,0,0,0)$ with shift 9. Its $j=1$ term has 162,120 entries. The $j=2$ transposed term has 1,044,646 entries. At its accumulation the running tensor buffers reached a batch-level live bound of **2,164,747 entries**, above the existing **2,000,000** limit. The dry stopped there, after **5,061,565** charged transitions and additions against **15,000,000**; wall time was 2.30 s and peak RSS 557,481,984 bytes. This identifies the first blocked batch for this implementation, not a lower bound for a differently scheduled or factored product.

The 101-row carry and all 400 selected crosses are unchanged. There is no new root value, full-group read, or correction claim.

[Dry receipt](p05_full32_metric_d9_weyl_full_projector-20261204.json) · [Audit](p05_full32_metric_d9_weyl_full_projector_audit-20261204.json) · [Preflight checker](../../../scripts/offshell11/p05_full32_metric_d9_weyl_full_projector.py) · [Audit checker](../../../scripts/offshell11/p05_full32_metric_d9_weyl_full_projector_audit.py).
