# Frozen trace-inclusive source lift in three active scalar profiles

September 13, 2026. Positive existence test in the four-profile span, with
the theta20 coefficient fixed to zero. No935 scan.

Use V_sigma=Omega+sum_(j=12,14,16) a_sigma,j s^((j-8)/2) Omega_(2j),
where Omega is the fixed primitive theta16 scalar and Omega_(2j)=L^j/j!.
Both branches must satisfy M_sigma V_sigma=N V_sigma=0. The COMPLETE
trace-inclusive map is U_sigma(STF h)+(21/11)tr(h)V_sigma.
Require its old F120 metric gauge identity, including the higher-theta
repair of the traceless part. This is not the incorrect condition
F120(V_sigma-Omega)=0.

First check every coordinate of the field-to-operator theta map on Omega:
reverse all32 spinor indices, multiply the selected metric signs, and compare
against the original sorted coefficient vector. Independently build the
index reversal and permutation sign without the bit-reversal shortcut.
The degree16 reversal sign is positive. Require equality, not equality up
to an unrecorded scale. Then the source field quantizes to the already bound
raw operator256A. Reuse the sealed complete odd-sector zeros and extreme
A block [[0,3960],[3960,0]]; no new full PBW matrix is needed.

Compute all B_j(q) values independently by combinatorial coefficient sums
and by paired Clifford occupation DP on ALL65536 Fock states. Use the
three rows q=8,3,6. Solve by exact integer Cramer determinants and normalize
rational coefficients on the device. The right-hand side, for sigma=+1,
is [-1013760,0,-2252800/13]; the minus branch changes every correction sign.
This enforces:
- M_sigma cancellation on its complete two-dimensional extreme support;
- N cancellation on both odd charge-three672 modules;
- 5*sigma*R(6)+42*C_sigma(6)=0 for the complete longitudinal gauge lift.

Check both2x2 M products exactly after clearing the exported denominator,
all sign-paired q sector identities, and the trace-gauge correction equation.
Recompute R(6) from the existing20480/13*(B10+2B12+3B14+4B16) profile,
not only its displayed final value. Check nonzero wrong-sign controls.

All coefficient and matrix products use int64 with explicit guards before
multiplication. Source coefficients<=1e6 and<=2e6 coordinates; tiny Cramer
entries<=2e7, but at most one target column appears in each determinant.
Verify safe determinant-term bounds before multiplying. Profile numerator
sums receive their own absolute-sum bound. Reconstruction failure is failure.

Bind source scalar and PBW receipts, M/N identities, the smaller graviton
profile, the old F120 trace identity and source/physical convention joins.
Four modes under the shared GPU lock, preserving any failed family.

A passing result establishes a new compatibility join into the existing
C_sigma. Homogeneity, Lorentz covariance and density of the nonnull locus
extend the polynomial M/N and F120 Ward identities globally. It does not
assert singular-fiber exactness, a cure for the known rank120 null failure,
gauge invisibility under the new Weyl observation, or irreducibility.
