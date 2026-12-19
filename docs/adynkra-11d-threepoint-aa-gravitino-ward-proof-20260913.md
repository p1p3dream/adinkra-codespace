# Complete declared A,A,psi cubic supersymmetry sector

Status: all four validation modes passed and were retrieved. Both fitted
couplings satisfy every row of the declared mixed supersymmetry sector.

## Fixed inputs, two unknown couplings

Keep the sealed component field, supercharge and kinetic conventions.
The Pauli gauge Ward benchmark has fixed b=12g in the declared two-term
ansatz. The known metric-three-form vertex is -1/4 integral h^(ab) T_ab.
The remaining unknowns here are g and lambda, where lambda multiplies
integral A wedge F wedge F. No published value is imposed in the solver.

Use the complete84,84,128 physical polarization bases at the already
certified complex noncollinear null triple. All32 supercharge components
are retained, giving28,901,376 complex coefficient rows.

## Normalization of the three columns

Let M_hat(F) denote the sum of the increasing-index rank-six and rank-two
Pauli matrices. The full-index Pauli matrix with b=12g is24g M_hat.
The two equal Grassmann variation terms give48g delta_psi^T M_hat psi.
The bound fermion-from-boson payload is six times the physical operator.
Consequently the Pauli variation in this sector is8g P, with

    P = (six_FB_p A_p)^T M_hat(F_q) psi_r
        +(six_FB_q A_q)^T M_hat(F_p) psi_r.

Let H be the full contraction of the actual bound boson-from-fermion
metric variation with the cross stress tensor, including symmetric
coordinate and metric factors. The hAA contribution is-H/4.

For the Chern-Simons term, variation under compactly supported fields or
modulo total derivatives gives3 lambda delta_A F F. Polarizing the two
remaining A legs gives another factor2, so its contribution is6 lambda C,
where C=delta_A(psi_r) wedge F_p wedge F_q uses increasing form coordinates.

Multiplying the complete sector by4 yields the system

    H=(32g) P+(24lambda) C.

The common denominator8 of the stored gravitino representatives multiplies
all three columns equally and does not change the fitted coupling values.

## Sparse metric and exterior-form support

Each external four-form strength has exactly two nonzero coordinates.
The metric cross term is assembled from all pairs of these supports. A
nonzero three-index intersection generates the F_(aI) F_(bI) term with
its exterior permutation and inverse-metric signs. Equal four-form supports
also generate every diagonal trace term. Nothing is discarded by assuming
that the trace contribution happens to vanish on a favorable state.

Disjoint four-form supports generate the Chern-Simons column, with the
complementary three-form index and full eleven-index orientation sign.
Overlapping supports give zero exterior product. These rules exhaust the
support, not a sample of polarizations.

Both bosonic variations are formed from the actual bound BF payload and
the full physical gravitino representatives. Likewise, the fermion-from-
boson matrices are read from the bound polynomial six_FB payload with
all momentum components and form selectors retained.

## Exact GPU products and independent verification

Pack the finite contraction matrices only after checking their actual
component bounds. The GPU guards require max|six_FB|<=8 and every narrowed
real or imaginary matrix entry to fit signed int8. The dense Pauli products
use cuBLAS integer-input, integer-accumulator matrix multiplication.
A separately written warp-cooperative DP4A kernel recomputes every complex
Pauli output coefficient and checks equality, not merely selected rows.

The declared bounds are |P_component|<2^22, |H_component|<2^15, and
|C_component|<2^10. Every coefficient is checked against them. Signed32-bit
accumulation suffices for the matrix products and column construction.
A pair of informative real/imaginary rows supplies an exact2x2 minor.
Cramer's rule fixes the two candidate coefficients on device; their common
fraction is reduced before testing every remaining row.

Minor determinants are below2^33, and the unreduced numerators are below
2^26 and2^38 respectively. The complete residual products fit signed64-bit.
No large Gram determinant, floating-point fitting or random identity test
is used. The binary exports the compact input factorization and exact fit
receipt; it does not pretend to export a new fully expanded local action.

## Interpretation and remaining gates

A zero residual would establish this entire declared cubic supersymmetry
sector at the stated physical kinematics. The same generic noncollinear
Lorentz-orbit argument used for the Pauli gauge benchmark can then extend
the result on that locus. The proof must retain that argument explicitly
when reporting a global generic on-shell claim.

It would not check the h,h,psi, h,A,psi or psi,psi,psi sectors, the complete
Einstein/gravitino cubic vertices, nonlinear supersymmetry transformations,
a full local BV deformation, off-shell auxiliary fields, or irreducibility.
A nonzero residual must be reported as such and analyzed within the declared
ansatz and conventions, not hidden by imposing the published coupling.

## Recorded result and generic orbit

All28,901,376 complex Ward rows vanish. Every dense Pauli contraction
also agrees with the independent integer DP4A implementation. Maximum
input components are4,16,16; maximum output components for P,H,C are
288,48,8. A two-row minor has entries

    [P,C,H] = [192,0,32], [-96,8,0],

with determinant1536 in the P,C columns. It yields

    H=(P+12C)/6,
    g=1/192, lambda=1/12, b=12g=1/16.

The coefficient values were solved from the rows, not imposed. Independent
unit changes in the P or C coefficient produce595008 and330240 nonzero
complex controls respectively. All four modes have payload SHA256
c512b4f5c97fbd7104ea3960fda7cf720776533757f78108e2e0433fc914eee8.
The normal executable took approximately0.401 seconds.

The stated structures and supercharge laws are Lorentz covariant. Any
ordered noncollinear orthogonal null pair over the complex numbers extends
to a Witt basis; mapping such bases and adjusting orientation on the
orthogonal complement gives an element of SO(11,C). Thus the momentum
locus is a single orbit. The full physical spaces and all32 charges were
checked, so the identity transports to that generic noncollinear locus.
This is an analytic orbit argument, not a second momentum evaluation.
Zero-momentum enlarged fibers and a separate treatment of degenerate
kinematics are not claimed here.

The Chern-Simons value agrees with the earlier externally adopted bosonic
normalization, but is now selected by this complete mixed supersymmetry
sector within the declared ansatz. The values are relative to the fixed
hAA normalization; they do not measure or fix Newton's constant. The
remaining cubic sectors and nonlinear transformation laws are still open.
