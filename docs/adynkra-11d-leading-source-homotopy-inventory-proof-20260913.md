# Finite source-homotopy module dimensions

## Character calculation

Weights are doubled orthonormal B5 coordinates: the spinor weights are
all five-tuples of signs, and vector weights are zero and +/-2 e_i.
Enumerate the symmetric monomials and distinct exterior subsets directly
on the GPU. Check all character histograms under the five simple Weyl
reflections and against their complete input dimensions.

Independently generate Exterior^n(S), n<=7, by the coefficient recurrence
for the product over the 32 spinor weights of (1+t e^weight). Compare every
weight coefficient needed for degrees 2,4,5,6,7, totaling 60719 checks.
No character or coefficient mismatch occurs.

For each product character chi, the trivial multiplicity is the constant
coefficient of chi times the Weyl denominator. It is computed as the sum
over the 3840 signed permutations w of det(w) times the chi coefficient
at rho-w rho, with doubled rho=(9,7,5,3,1). Every summand is exported.
Unsigned sums are distinct controls, not alternative multiplicities.
The independent small representation checks give End(W)=2, scalar counts
0 in Sym^2(S), 1 in S tensor S, and 1 in Exterior^2(S).

## Dimensions of the precise leading-order spaces

Columns below are full vector-spinor W, spinor 32, and their 320 complement.

| Space | W | 32 | 320 |
|---|---:|---:|---:|
| Ambient gauge parameter Sym^2(S) tensor Exterior^5(S) | 22 | 7 | 15 |
| Degree-2 ideal contribution V tensor Exterior^5(S) | 3 | 1 | 2 |
| Quotient gauge-parameter space Gamma_2 tensor Exterior^5(S) | 19 | 6 | 13 |
| Ambient target Sym^3(S) tensor Exterior^4(S) | 45 | 14 | 31 |
| Degree-3 ideal contribution V tensor S tensor Exterior^4(S) | 19 | 6 | 13 |
| Quotient target Gamma_3 tensor Exterior^4(S) | 26 | 8 | 18 |
| Previous term Gamma_1 tensor Exterior^6(S) | 6 | 3 | 3 |
| Initial term Gamma_0 tensor Exterior^7(S) | 1 | 1 | 0 |

All rows are Hom from the named input representation to the indicated
space. The quotient subtractions use the specific degree-2 and degree-3
exact sequences in the contract. They are not estimates of map rank.

## Rank predictions from the previously bound minimal resolution

At total internal degree 7, the earlier exact minimal resolution has only
F4=W. There is no F5, F6 or F7 generator at this internal degree. Thus the
first two differential kernels in this fixed-degree Koszul sequence have
no additional cohomology. It follows that the 26-by-19 gauge differential
has image dimension 19-(6-1)=14. The 32 and 320 image dimensions are 4
and 10. The closed target space has dimension 14+2=16, split as 5 and 11.

These rank statements use the bound resolution/exactness premise as well
as the new character computation. They are not ranks of a newly exported
26-by-19 matrix. In particular, treating all 19 gauge columns as independent
would be wrong: five parameter directions have zero image.

A comparison allows two physical normalization parameters. In quotient
coordinates the eventual linear system has 26 rows and 19+2 columns;
in ambient coordinates it has 45 rows and 22+19+2 columns. The next task
is to construct complete tensor bases and the actual differential, then
solve for the source difference. Counts alone do not supply these maps.

## Reproducibility and boundary

Version 1 counts the gauge and target spaces. Version 2 reproduces those
counts and adds the previous two terms plus the independent exterior
recurrence through degree 7. Both pass all four modes. Version 2 normal
execution took 0.182993s, replay 0.197464s. Its payload SHA256 is
7916b768464503bf2fdbe2da803018f81d833fb21ab4a73e19738fba8208ca0b.

All histograms, Weyl sums and multiplicity arithmetic are integer device
calculations. The largest product-character dimension is below 8e10;
even the conservative 3840-fold absolute sum is below 3.1e14, within i64.
Individual histogram multiplicities fit i32. Host work is orchestration,
compilation, input/output, hashing and receipt checking.

This finite module concerns a leading p=0 source-gauge comparison. It is
not the unrestricted graded common-parent module, does not solve the
full source comparison, and does not establish irreducibility.
