# Exact two-radical coinduction control

In the ordered PBW chart (1,a,b,ab), use the transpose of the regular left action, i.e. the coinduced module for the ordinary order-reversal anti-involution fixing a,b. Its inherited grading is (0,−1,−1,−2) with δ of degree 2 and a,b of degree 1. This is **not** an assertion that the enlarged equations are the opposite-momentum Ward dual of the fields.

The common-null socle of the field is the span of e₀=1*. Indeed a kills only vectors with a* and (ab)* coefficients zero, while b kills only those with b* and (ab)* coefficients zero. In particular there is no invariant splitting of this line as a trivial summand: e₀ is an a descendant and every map onto a trivial summand kills such a descendant. Enlarge the equation lattice by replacing e₀ by e₀/δ. The fibre kernel and cokernel of inclusion are each one-dimensional, killed by a,b, and the first-normal factor is +1. The swap is induced by the algebra involution a↔b, ab↦δ−ab.

The polynomial-matrix checker gives field and equation null ordered ranks (1,0) and both eigenlattice inclusion indices 1. Hence the full index is 1+1+0−1=1, agreeing with D=diag(δ,1,1,1). This is a nonsplit one-crossing symbol, not a square Ward Hessian: distinct null ranks prevent an opposite field-dual identification when opposite label transport preserves the two lines. No contradiction of the stronger index gate. No physical replay.

Run rustc --edition=2021 -O main.rs, then run the binary and compare to exact.log.
