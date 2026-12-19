# Neither-pure (2,2): rank-one normal slice, finite bound and exact empty cut

> **Whole-slice closeout:** the [finite-algebra unit certificate](p05_doublet_carrier_rank4_both_two_nonpure_rank1_slice_finite-20261202.md) now closes the named fixed-left slice, without relying on this note's amplitude-coupled sample cut. The six-variable chart remains separate.

> **Superseded amplitude-coupled traces:** the historical emitter in this note used separate left/right amplitude factors against a common deviation factor. See the [corrected literal chart](p05_doublet_carrier_rank4_both_two_nonpure_rank1_quadratic-20261202.md). The projected rank equations are unaffected; do not use historical amplitude-coupled results as tests of physical reciprocity.

**Result.** On the pivot below with fixed left normal \((1,2,6,10)\) and right normal \((1,y_1,y_2,y_3)\), the characteristic-zero rank-one normal locus has dimension at most zero. The cut \(y_3=5\) has a characteristic-zero unit certificate, after reconstructing the ratios and imposing all residual equations. Its localized profile scheme before those residuals has length four, so this is not an empty-pivot test. The result does not bound the dimension of the six-variable normal chart or certify that the fixed-left curve is wholly empty.

## Literal matrices and the pivot

Take the first adjugate row of each literal four-square profile. Invert the first entry of each row, the first components \(-n_{L,3},-n_{R,3}\) of both deviation directions and the joined graph determinant. The checker forms the 12 rows of H and the pinned outer normals from the archived profile frames, join and literal corrected returns. It builds \(B=[B_L\ B_R]\), and multiplies both deviation columns and both actual amplitude directions by the same factor \(\sigma=\det(T)(-n_{L,3})(-n_{R,3})\). The sign on the right response in the outer normal rows is \(\mu=-I_2\).

Use rows 5, 6, 9, 10 of \(B\) (one-based numbering). With unknowns and rows grouped by middle generator, this pivot is two copies of the same two-square \(M\). Hence it is invertible if \(d=\det(M)\ne0\). Use its adjugate separately on both generators to build the four-by-two \(A\) so the solution of the pivot rows of \(B u + D t=0\) is \(u=A t/d\), where \(D\) includes the common factor \(\sigma\). Define

```
R = d D + B A
X = -R[1,L]
Y = R[1,R]
r = X/Y
U = A (Y,X)^T
K = (X sigma lambda_L, Y sigma lambda_R)
```

Invert \(X,Y,K_1,U_1\). Normalize \(t_L=1\), then \(t_R=r\) and the reciprocal amplitudes are \(s_L=r\omega,s_R=\omega\). In the scaled system \(u=U/(dY)\), so \(\omega=U_1/(dK_1)\). The other projected rows are all entries of \(R(Y,X)^T\) off the defining row and the four pivot zeros. The remaining amplitude equations are \(K_1 U_j-U_1 K_j=0\) for \(j=2,3,4\). The solver saturates successively by each of the ten localization factors. They make \(r\omega\) a unit. In particular, this chart does not delete the both-lambda-zero fibre in the overall problem; it describes the part where the first amplitude coordinate is a pivot.

## Dimension bound on the fixed-left curve

Use just projected residual row 2 before saturation. For this test the polynomial comes from the raw adjugate circuit without polynomial division. The projective closure of every candidate on the curve lies in the common zero locus of the two homogenized profile determinants and the homogenized residual numerator. At the split prime 1009 with \(i=469\), the affine cone dimensions of the profile equations, the profile equations at infinity, and the profile-plus-residual equations are respectively \(2,1,1\). All scalar denominators in the circuit are units under this reduction. If a leading degree drops upon reduction, the homogeneous special fibre adds at most the profile's infinity locus, also of cone dimension one.

Degree-by-degree rank comparison of the homogeneous coefficient matrices gives that the characteristic-zero quotient has Hilbert function bounded above by that of this full projective special fibre. Thus the characteristic-zero projective residual locus has dimension at most zero, even before localization. This argument uses a closed homogeneous bound, not emptiness of an open modular saturation.

## Exact unit on the finite cut

Over \(\mathbb Q(i)\), add \(y_3-5\). The profile ring has length four and retains length four with the specified pivots inverted. Build all seven nontrivial projected rows and three amplitude rows in that ring. The checker verifies the lifted polynomial identity \(\sum_j c_j f_j=1\) in the original polynomial ring, where \(f_j\) are the profiles, the cut and the cleared residuals. The unsaturated ideal on this cut is already unit; the ten-factor saturation is unit as well. No paired-target, TN-kernel or metric equations were tested.

## Still open

The entire rank-one pivot chart with variable left normal has not been saturated. The generated six-variable exact input reaches the literal profile stage, but the quotient normal forms for the joined-solve correction columns have not finished. The fixed-left bound does not exclude isolated points outside the finite cut. The other pivots, projected rank zero, amplitude-matrix rank drops and the both-lambda-zero fibre remain separate.

[Replay and full-chart emitter](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_rank1_locus.py) · [Receipt](p05_doublet_carrier_rank4_both_two_nonpure_rank1_locus-20261202.json).
