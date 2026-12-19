# Local scale and the first possible Riemann gauge orders

19 November 2026. Scope: the source-fixed Eq. (25) bosonic frame and the direct, off-shell Riemann block on the canonical \(H_{320}\oplus\Psi\) source. This is not a theorem against all choices of 11D prepotential.

## An algebraic gauge shift cannot remove the scale

Use the nonnegatively graded local operator algebra \(\mathcal D\) of formal momenta and spinorial derivatives, with degree 1 for \(D_\alpha\) and degree 2 for \(p_a\). Its Clifford relation \(D_\alpha D_\beta+D_\beta D_\alpha\propto p\) is homogeneous. The degree-zero piece consists of constants, and the positive-degree pieces form an augmentation ideal.

The declared \(R_H\) block is homogeneous of operator degree 5: first \(D H\) enters the frame, then two momenta enter Riemann. The \(R_\Psi\) block is homogeneous of operator degree 4 and nonzero. In particular the exact \(p_0^2\) coefficient in \(R_{0101}\) on the unit scale is \(-2\). Across all 320 canonical \(H\) basis columns, 1,210,240 nonzero curvature coefficients have degree 5, versus 1,100 scale coefficients of degree 4.

For any local gauge operator column \((K_H,K_\Psi)\) in the Riemann kernel, the degree-four coefficient of \(R_HK_H+R_\Psi K_\Psi\) is \(R_\Psi K_\Psi^{(0)}\). Therefore \(K_\Psi^{(0)}=0\). This argument applies to every parameter component and does not require assuming that the parameter is a vector. It does not rule out solving a positive-order gauge condition with inverse derivatives, which is not a local polynomial equivalence.

## The next operator degree is also forced

At degree five, the potential contributions are an algebraic \(H\) shift \(H^a_0\) and a single-spinor-derivative shift of the scale. At each derivative label, the metric coefficient is constant in momentum. The actual target Riemann map is injective on these constant symmetric metrics as a polynomial in all momenta: evaluating at coordinate-axis momenta isolates all 66 metric entries. Thus the \(H\)-generated metric must cancel the conformal scale metric entry by entry, not just at a selected momentum.

The diagonal Eq. (25) frame coefficients force \(H_0^a=C^{-1}\Gamma^a t\) with the same spinor \(t\) for all \(a\). The canonical gamma trace of this proposed conformal direction is

\[
\sum_a \Gamma_a C^{-1}\Gamma^a t=-9 C^{-1}t.
\]

It is invertible in the pinned relative convention, so \(t=0\). Hence \(K_H^{(0)}=0\) and \(K_\Psi^{(1)}=0\). The arithmetic regression checks 11,264 diagonal frame cells and the exact 32-by-32 trace multiplier, with Lorentz signs and charge inversion included. Any local \(K\) of the complete operator, if it contains this Riemann block, consequently begins at degree at least 1 into \(H\) and degree at least 2 into \(\Psi\).

Nor does a regular Lorentz-equivariant graph \(\Psi=L(H)\) recover the *specified matched vector lift*. There is no degree-zero scalar homomorphism from \(320\), and the only degree-one possibility would require the 32-spinor to occur in \(320\); the gamma trace is precisely the removed 32. Thus \(L\) starts in operator degree at least 2. Its composition with the degree-one \(H\) variation cannot equal the nonzero degree-two divergence required by the matched vector trial. This does not exclude a changed source geometry or a different gauge complex.

## First nontrivial combined solve

At total curvature degree 6 the unknown operators are \(K_H^{(1)}\) (10,240 \(D H\)-parameter coefficients), \(K_\Psi^{(2)}\) (496 two-spinor and 11 momentum coefficients), and the 11 entries of a constant metric-gradient parameter. The two-spinor part of the metric must vanish: at each exterior label the constant-metric Riemann map is injective. The momentum-linear metric part must be a diffeomorphism, because the degree-one homogeneous metric kernel of the target Riemann block is exactly the eleven target gradient directions. This yields a finite coefficientwise system on the first allowed local orders. Its solutions still have to be tested against the hook, four-form, and gravitino sectors.

The literal degree-six matrix has 33,462 rows, 10,758 columns, and 245,698 nonzero integer entries. It has a modular rank witness of 10,230 and 528 independent rational null vectors verified coefficientwise in the original integer matrix. The upper and lower bounds agree, proving nullity 528. The projection to the 11 metric-gradient coordinates has rank 11, since the modular lower bound fills its target. Its kernel therefore has dimension 517. Surjectivity here concerns the full coefficientwise Riemann kernel, not a Lorentz-equivariant gauge map satisfying the remaining curvature sectors. The exact basis is recorded in `results/fk_eq40_20261031/physical-riemann-leading-local-kernel-20261119.json`, SHA-256 `9a8ae0e2c07187a3a61484613c363cfa88c6a7bbb2d417819097e03396883225`.

The [exact first-order hook restriction](physical-fk-first-local-hook-gauge-20261119.md) cuts this 528-dimensional kernel to eleven and identifies the unique lift of each metric gradient. The conditional Eq. (40) four-form then excludes all eleven.
