# Reduced null-Clifford sections for the trace-compensated source

This experiment concerns the auxiliary-corrected source, not the frozen uncorrected physical descendant. At (p=e^0+e^1), the raw superderivative bracket is diagonal with 16 nonzero and 16 radical directions. The calculation quotients by the radical, retaining the exact ordered monomials in the 16 active derivatives. The remaining squares use the literal bracket normalization. An identity in this reduced algebra acts on every module of that algebra, but does not by itself give a section in the full superspace algebra or a covariant local identity at arbitrary momentum.

## Three-form quotient

Two exact first-order sections lift (A_{234}) and (A_{123}) modulo (p\wedge\Lambda^2 V). They obey the trace-free constraint on the two-form spinor source. The rational solves used 880 unknowns and respectively 639 and 276 equations, including all active exterior orders that arise. Independent Rust replay of both identities used the production PBW potential and projected the result only after summing momenta at the reference null point. It reproduced the exact unit output in each case and no other output.

Under Spin(9), the two representatives lie in the inequivalent transverse (84) and longitudinal (36) components of the 120-dimensional potential quotient. The first-order source operators and gauge projection are equivariant for this little-group rotation subgroup. Their orbits span both irreducible components, so the two sections imply surjectivity onto the whole three-form quotient over the reduced algebra. This statement is about the three-form readout in isolation.

Receipts: `null-clifford-A3-linear-section.json`, `null-clifford-A3-direct-replay.json`.

## Coupled gravitino test

The projected connection term by itself is not the gravitino map. The full map retains the (DA) term even if (A) is pure gauge modulo (p\wedge). Using this full map, the chosen one-derivative lift of the literal (A_{234}) representative with its prescribed transverse partner fails an 864-row exact system. The test for algebraic source sections with (A) pure gauge and a prescribed independent physical gravitino component gives zero of 128 sections. Neither result rules out higher-order sections, different representatives, or coupled superspace targets with nontrivial derivative relations.

Authoritative receipt: `null-clifford-actual-coupled-section-v2.json`. The J-only diagnostic and the earlier coupled receipt do not certify physical gravitino sections.

## Metric test

The one-derivative typed frame source has no universal section for an arbitrary transverse (h_{23}) amplitude in this null gauge, either literally or modulo the metric gauge. The rational left witnesses verify against 356 and 340 exact rows, respectively, with 160 unknowns per problem. The quotient witness has 17 nonzero terms and also annihilates the independent even scalar contribution. It pairs nontrivially with 224 degree-three source terms, so it is not an all-degree certificate. The test is for a specified arbitrary amplitude, not for the entire coupled physical null multiplet.

Receipts: `null-metric-clifford-section.json`, `null-metric-degree-diagnostic.json`. All receipts are in `results/fk_eq40_20261031/physical-fk-pure-primitive-source-20261119/`.

## Lifts on the actual physical solution module

The [full reduced null solution](physical-fk-unchanged-descendant-nonnull-obstruction-20261119.md#exact-full-reduced-solution-at-the-reference-null-momentum) supplies correlated three-form, gravitino and metric states. The independent-amplitude restrictions above do not apply to these states.

The standalone 1,760-source block has a section for the physical three-form and gravitino simultaneously modulo their gauge arrows. Write `D_raw=sqrt(i) d`, `psi=-2 sqrt(i) v`, and `Z=sqrt(i) z` in the pinned descendant normalization. A verified solution of the gauge-quotient equations is

```text
z  = -(673/29) e^0 wedge v + (17/29) W9 Gamma^0 v
U  = (25 P0/28 + 11 P1/8 + P2) Z
```

The stronger test with both primitive potentials zero and literal representatives does **not** fit the two-coefficient connection ansatz. The earlier positive literal receipt mistakenly gave that solve access to extra columns from the separate gauge-quotient calculation. It is superseded by `reduced-null-physical-auxiliary-free-a3-lift-v5.json`, which keeps the two systems disjoint. The gauge-quotient result survives this correction. Zero primitive curvature is not the same as zero primitive potentials.

Separately, the typed frame input `H=-i Gamma^0 v/(2 sqrt(i))`, with scale zero, gives the literal transverse trace-free metric. All 16,896 metric coefficients and 256 input gamma traces agree. The receipt is `reduced-null-physical-typed-metric-lift.json`.

Both the compiled PBW contraction and an independent ordered-derivative replay give zero for the strict three-form operator on this metric input. The nonzero typed mutation gives 132 cells and the production component-jet potential normalization is fixed. The receipt is `reduced-null-physical-typed-H-induced-A3-v2.json`. All lifts here are at one reduced null momentum, not source-local polynomial maps valid at generic momentum.

### One source for all three physical fields

Combining those (H) and (U) coefficients with the scale set to zero gives one source. An independent direct application of the emitted (U)-to-(A_3) coefficient agrees on the full 165-coordinate potential on each of the 256 Fock states. The literal gravitino also agrees, before taking its gauge quotient. The primitive *curvature* vanishes on all states: the combined primitive potential has 14,208 nonzero coefficients but is (p)-exact. Thus the source realizes all 256 physical states with no primitive curvature, not with zero primitive potentials.

The complete witness is `reduced-null-combined-source-witness-v2.json` (SHA-256 `93f3b506b28df1f41ba6d071e44b825a657d0a6176f357c030ab86b74dd7169a`), and the replay is `reduced-null-combined-source-verified-v2.json`. The calculation checks 16,896 metric cells, 84,480 real/imaginary cells of the typed (H)-to-(A_3) cross-term, and 42,240 literal (U)-to-(A_3) cells. All 256 connection, Rarita, and primitive curl checks pass.

On the active null Clifford algebra, any module is a sum of minimal Fock modules. The calculation gives a preimage of the unique coupled physical solution tensor on the minimal module, so tensoring with the multiplicity space lifts the same solution in the reduced superspace realization. Equality with the physical quotient also needs a metric derivative equation; the ordinary Euler equations and zero primitive curvature are not sufficient by themselves.

### The missing metric equation and a gauge-invariant selector

A counterexample uses exactly the same typed metric input as the complete lift, with the two-form spinor and scale set to zero. The strict (H)-to-(A_3) output is zero, so the three-form, gravitino, and primitive potentials all vanish. The transverse metric satisfies Pauli-Fierz, but (d_0h_{23}=-1) at Fock state 1 while its required gravitino partner is zero. The difference is not metric gauge. This gives 352 nonzero transverse cells of the missing equation and excludes the naive Euler-only selection.

Write (mathcal R) for the ordinary linearized Riemann operator. With the pinned raw normalization, the gauge-invariant selector is

```text
Sigma_alpha = D_alpha R(h) + (1/2) R[(C Gamma_(a))_alpha psi_(b)] = 0.
```

The parentheses symmetrize the metric indices. A pure gravitino gradient changes the expression inside the second Riemann by an ordinary symmetrized metric gradient, so this equation is well-defined on the gauge quotient. The [selector receipt](../results/fk_eq40_20261031/physical-fk-pure-primitive-source-20261119/reduced-null-euler-metric-selector-gate-v2.json) verifies 540,672 coefficient cells, including 1,408 nonzero longitudinal pairs that are exactly of metric gauge form. After choosing the radiation representatives, the equation with the invertible active (D_0) fixes all of (h) from (psi). The exact three-form and Rarita solution then gives all remaining derivative relations.

On the nonzero null cone, impose zero primitive curl, the ordinary Euler equations, and this selector on the extracted fields. The resulting source space maps onto the full physical massless target by the simultaneous lift, and contains only that physical target modulo its curvature-invisible kernel by the selector and the descendant calculation. All these conditions are polynomial, gauge-invariant and compatible with the superspace action; the equality follows first at the reference null momentum and then by Lorentz transport. This remains an on-shell quotient for this changed source. It does not say the invisible kernel is generated by the displayed gauge arrows over the full momentum ring, or construct an off-shell action.

### No lift with both primitive potentials zero in this reduced source

This narrower negative statement is now independent of the initial ansatz cutoff. The physical target solution on the minimal Fock module is unique up to scalar, so its one-dimensional solution line is invariant under the connected compact Spin(9). The spin action on the Fock module is induced from the orthogonal action on the sixteen active Clifford generators. The solution line is a trivial representation, since Spin(9) has no nontrivial continuous characters. The metric is determined by the equivariant active derivative relation. Any proposed source can therefore be averaged over Spin(9) without changing the required output or the zero primitive potentials. The exact source gauge lifts allow the three physical outputs to be put in the literal radiation representatives without changing the primitives.

The odd Fock states transform as the physical 128. A Spin(9)-equivariant vector-spinor input from those states has just two directions, (v) and (Gamma^0 v): the eleven-vector restricts to (9+1+1), the spinor to (16+16), and only the transverse (9otimes16=128+16) can supply a 128. Both directions lie in the gamma-traceless frame source and give zero typed three-form. The replay additionally checks that the other frame input, (H=v/sqrt i), has zero metric. The even (44+84) contains no scalar, so the independent scale cannot contribute on the averaged lift.

Zero primitive potentials would require (pwedge Z=C^{-1}DA+W^2psi/4) exactly. The general connection is a particular solution plus (pwedge Y). An averaged (Y) has the same two vector-spinor directions above. In Fock state 3, the transverse (A_{246}) coefficient from the particular connection is (-37i/14), while the target is (-i). Both adjustments, and both frame inputs, give zero in that coefficient. This one exact row excludes the lift with both primitive potentials zero over the complex numbers. It is compatible with the positive zero-primitive-curvature lift and does not cover sources with nontrivial radical derivative action, different gauge laws, or a different extraction.
