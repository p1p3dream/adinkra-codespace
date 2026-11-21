# Leading boson coaction homotopy inventory

For W=S tensor (Sym^2 V plus Exterior^3 V), the exact multiplicities are
[67,37,60,10,25,4,2,1,1,1,1]. At internal degree five:

| Position | Ambient | Ideal | Quotient |
|---|---:|---:|---:|
| Gamma_3 Exterior^2 S target | 67 | 37 | 30 |
| Gamma_2 Exterior^3 S gauge | 60 | 10 | 50 |
| S Exterior^4 S previous | 25 | 0 | 25 |
| Exterior^5 S initial | 4 | 0 | 4 |

The sole homology at this internal degree is the spinor gauge parameter,
located in the gauge position, not the target. Hom(W,S) has dimension two.
Thus the image and closed-target dimension is 50-25+4-2=27. It is not 29.
These bounds use the already bound minimal resolution completeness premise.
An actual rank-27 image minor is still required; this inventory is not one.

The device builds fifteen exact weight histograms, checks their dimensions
and Weyl symmetries, and exports all 3840 signed Weyl terms per count.
An independent exterior-product dynamic program agrees on 12411 entries.
A conservative unsigned sum bound is below 8e13, inside i64; histogram
entries fit i32. The source W weights are precomputed on device to avoid
repeating three-form unranking inside the larger tensor histograms.

All four modes pass with identical payload SHA256:
9c27bbecc937cd9178071446978be3228cc1ab345344ffd632941f4a7a0e65f3.
Memcheck 0.726163s, synccheck 0.480625s, normal 0.202376s, replay 0.192541s.
No coefficient homotopy, momentum-dependent coaction or irreducibility
result is claimed by this inventory alone.
