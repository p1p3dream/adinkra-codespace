# Whole fixed-left rank-one slice: finite-algebra unit certificate

**Result.** The named recoverable rank-one slice at \(n_L=(1,2,6,10)\) is empty over \(\mathbb Q(i)\) after saturation, with \(n_R=(1,y_1,y_2,y_3)\) free. The amplitude-block pivot uses literal rows \(5,6,9,10\), the projected ratio is recovered from row 1, and the first left amplitude coordinate is the amplitude unit. This is the slice of 9f43f131, not the six-normal chart or the first-four H-TN pivot.

## Exact finite starting algebra

Use the two literal profile equations and raw projected residual row 2. With the \((y_1,y_2)\) block ordered before \(y_3\), the monic profile basis has leading monomials \(y_1 y_2,y_1^2,y_2^3\). The profile ring is a free rank-four module over \(\mathbb Q(i)[y_3]\), with basis \((1,y_1,y_2,y_2^2)\).

In the actual pivot let \(R\) be the cleared two-column projected matrix, \(X=-R_{1,L}\), \(Y=R_{1,R}\). The first unforced residual is \(f_2=Y R_{2,L}+X R_{2,R}\). Its checked normal form has degree 28 and 108 terms. The checker builds the exact multiplication matrix \(M_{f_2}\) on the four profile generators and checks each column by reduction. Its determinant has degree 112, so the profile-plus-row-2 quotient has length 112 over \(\mathbb Q(i)\). This follows from the degree of the determinant of an injective endomorphism of the free polynomial module, or its Smith invariants.

The norm annihilates that quotient by the adjugate identity. Its square-free support has degree 45 with factors of degrees \(1,1,1,4,4,34\). These are the derived support of the whole algebra, not independently chosen \(y_3\) samples.

## Removing all support in the named units

- The linear factor \(y_3\) makes the named right deviation pivot zero.
- On each of the other two linear factors and both quartics, form the exact characteristic-zero quotient by the profiles, row 2, and the corresponding factor. The resulting lengths are \(1,1,4,4\). Exact reductions make at least one named response pivot zero in each algebra. Inverting that pivot kills the component. No residue-field extrapolation is used on these four factors.
- On the degree-34 factor, the ambient algebra before row 2 is finite free of length 136. The checker verifies the monic profile basis transports to the split prime 1009, \(i\mapsto469\), with the same standard monomials. In this finite algebra, the next literal projected residual, row 3, has an exact modular unit identity. Equivalently its 136-dimensional multiplication map has determinant a residue unit. Finite freeness then certifies unit multiplication over \(\mathbb Q(i)\) on this factor, **before any pivot saturation**. This is not an empty open special-fibre inference.

The factors cover the exact norm and hence every geometric point of the initial finite algebra. Nilpotent thickness does not restore a component killed by a named unit or by a unit residual: the factorwise checks lift across the nilpotent factor powers. The saturated ideal on the selected slice is therefore the unit ideal. No point reaches the remaining correction/amplitude tests or the paired targets; there is no survivor to reconstruct. The earlier amplitude normalization caveat does not affect this certificate, which closes by projected rows and units alone.

The six-variable elimination is separate. Its existing jobs were not restarted or duplicated.

[Replay](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_rank1_slice_finite.py) · [Receipt](p05_doublet_carrier_rank4_both_two_nonpure_rank1_slice_finite-20261202.json). Replay uses Singular and python-flint 0.9.0.
