# First-momentum three-form and four-form comparison inventories

Work over C in the finite-dimensional Spin(11) category. Let
Gamma=C[lambda]/(lambda C Gamma^a lambda), with k=lambda partial_theta.
The independent first jet of the potential is W=V tensor Exterior^3(V),
dimension 1815. Its antisymmetric field strength is W_F=Exterior^4(V),
dimension 330. Both inventories are at total internal degree eight.

| Target | W ambient | W ideal | W quotient | W_F ambient | W_F ideal | W_F quotient |
|---|---:|---:|---:|---:|---:|---:|
| Sym^3(S) tensor Exterior^5(S) | 96 | 34 | 62 | 32 | 11 | 21 |
| Sym^2(S) tensor Exterior^6(S) | 43 | 5 | 38 | 10 | 1 | 9 |
| S tensor Exterior^7(S) | 10 | 0 | 10 | 3 | 0 | 3 |
| Exterior^8(S) | 1 | 0 | 1 | 1 | 0 | 1 |

The lambda-degree two ideal is V and its degree-three part is V tensor S,
as supplied by the previously bound resolution. That resolution has no
internal-degree-eight homology. Exactness of finite-dimensional equivariant
Hom then predicts gauge-image and closed-target dimensions 38-10+1=29 for W,
and 9-3+1=7 for W_F. These are not newly measured differential ranks.

The device enumerates all relevant spinor symmetric/exterior monomials and
form-index tuples, forms 15 doubled-weight histograms, checks dimensions and
simple Weyl reflections, and evaluates the signed 3840-term Weyl sum. The
independent exterior-product dynamic program agrees at 116643 coefficients
in each run. The eleven multiplicities are respectively
[96,34,43,5,10,1,3,1,1,1,1] and [32,11,10,1,3,1,1,1,1,1,1].
The last five are independent character sanity checks including End(W)=3
and End(W_F)=1. Conservative absolute Weyl sums are below 8.4e15, within i64.
Histogram counts fit i32. Four validation modes agree byte-for-byte.

Payloads:
- Three-form jet: 1778fb2108f24c0908586cb24948252c3851c4d9b4287f47ed3c9d0a41feeebf.
- Four-form: 64db76f281126804531051a3a364c8a558eef9606054626599cbe5155b954d47.

The field-strength route is smaller, but passing to it is not permission to
throw away the 1485-dimensional kernel of W -> W_F. The analytic closure
right side factors through W_F. The complementary hook component is closed
and therefore exact by degree-eight exactness, but no explicit hook gauge
witness is exported here. No global three-form comparison, irreducibility,
off-shell formulation, or new dynamics follows from these counts.
