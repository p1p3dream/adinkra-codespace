# The unchanged descendant only admits pure-gauge polynomial matter potentials

The timelike obstruction is an identity on the ordinary target. It does not
require a free source or an ansatz for its field content. With regular
polynomial operator readouts into the ordinary PBW potential slots, **any
source that retains the unchanged descendant has zero matter curvature**.
If it also realizes both literal ordinary matter gauge arrows, their
exact gauge module splits off from the source. No choice of constrained
replacement source changes this conclusion within these hypotheses.

## The universal compatible matter target

Work over \(R=\mathbf Q(i)[p_0,\ldots,p_{10}]\) with the pinned PBW algebra
\(\mathcal D\), free over \(R\). Let \(P_m\) denote the free right
\(\mathcal D\)-module of three-form and spinor one-form potentials. Let
\(\mathcal P_m\subset P_m\) consist of potential columns satisfying the
unchanged full identity
\[
     C^{-1}D(p\wedge A_3)=-\tfrac14W^2(p\wedge\psi).
\]
The [timelike prolongation](physical-fk-unchanged-descendant-nonnull-obstruction-20261119.md)
uses the translation bracket and the two ordinary curls, and does not
assume a source extraction. It forces both curvatures to vanish on the
timelike open set. Each curvature of a polynomial potential has
coefficients in the free central PBW basis, so vanishing on this open
set means every coefficient is identically zero. Exactness of the
ordinary polynomial curl complex now gives
\[
 \mathcal P_m=G_m,\qquad
 G_m=\operatorname{im}(p\wedge:\Lambda^2\mathcal D\to\Lambda^3\mathcal D)
      \oplus\operatorname{im}(p:\Sigma\mathcal D\to V^*\otimes\Sigma\mathcal D).
\]
The reverse inclusion follows from the two zero curls. This identifies
the universal compatible module itself, not only its fraction-field
rank. A constrained source may map to it, but cannot produce any other
regular potential values. If it also retains the stricter fixed relation
\(\psi=\psi(A_3)\), the separate
[injectivity theorem for the paired matter curls](physical-fk-frozen-ordinary-kernel-factorization-20261119.md)
forces \(A_3=\psi=0\), not merely pure gauge.

## What realizing the literal matter gauge arrows would do

Let \(M\) be a right \(\mathcal D\)-module with compatible regular
matter readout \(L_m:M\to P_m\). Factor \(L_m\) through \(G_m\)
by the equality above. Suppose \(K_B,K_\epsilon\) lift the independent
ordinary matter gauges and \(K_BE_1=0\) on the source, where
\(E_1=p\wedge:\Lambda^1\to\Lambda^2\). Exterior Koszul exactness and
injectivity of the spinor gradient identify the parameter quotient with
\(G_m\). The two arrows induce \(s:G_m\to M\), and the literal
potential-image identities give \(L_ms=I_{G_m}\). Thus
\[
       M\simeq \ker L_m\oplus G_m,\qquad
       x\longmapsto (x-sL_mx,L_mx).
\]
No polynomial gauge-fixing of the **ambient free** potential module is
claimed: the projection here has domain \(M\) and uses the restricted
readout into \(G_m\). If the lifted matter gauges also keep the metric
unchanged, their summand contributes nothing to the ordinary curvature
map or the gauge-quotiented source. This splitting is stronger than
the [nonzero central \(\operatorname{Tor}_2\) class](physical-fk-frozen-strict-tor-gauge-20261120.md):
the whole gauge resolution, with ranks \((87,11,1)\) per PBW word,
occurs as a direct summand after computing central \(\operatorname{Tor}\).
These are generator and relation counts, not propagating modes.

## If the additional metric selector is retained too

On \(G_m\), the literal metric response to the pure gravitino gradient
is itself an ordinary metric gradient. The additional
[metric derivative selector](physical-fk-metric-selector-forces-Einstein-20261119.md)
then gives \(D_\alpha\mathsf R(h)=0\) for every \(\alpha\).
Their bracket forces all momentum multiples of \(\mathsf R(h)\) to
vanish, hence \(\mathsf R(h)=0\) for regular polynomial outputs.
Ordinary metric exactness gives \(h=p\odot\xi\). Thus with both
identities the compatible polynomial potential module is **exactly the
full ordinary gauge image**, of generic central rank \(11+45+32\)
per PBW word. If the ordinary vector arrow also lifts, the same
argument splits off this full image, leaving only shifts invisible to
the potential readouts. The selector is an additional hypothesis;
the matter descendant alone makes no such statement about the metric.

This is an obstruction to a nontrivial **off-shell** \(F,K\) with the
unchanged identities and ordinary regular readouts. It does not compute
the kernel **after** a nonflat momentum specialization. In particular,
neither the nonzero exact-shell physical multiplet nor the explicit
origin-supported jets can be recovered by specializing the polynomial
kernel computed here. A changed descendant or a target not embedded in
the free ordinary polynomial potential module is outside the argument.

## Exact replays

The [certificate](../results/fk_eq40_20261031/physical-fk-frozen-universal-polynomial-potential-split-20261120/)
binds fresh replays of the 63,360 first and 168,960 second prolongation
rows, the ordinary target exactness checks, the metric selector's
11,264 gauge-response checks, the 2,025 coefficientwise strict-matter
Gram comparisons, and the literal central Koszul gauge cycle.
The module deductions above are separate from the rank replays.
