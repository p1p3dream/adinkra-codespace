# Necessary fibre jump for a coherent equivariant extension of the ordinary waves

Work after scalar extension to an algebraically closed field of characteristic zero. Assume the published ordinary-wave comparison on the punctured null cone. Let W be any coherent Spin(11)-equivariant sheaf on the reduced affine null cone that restricts there to the physical wave bundle, as an equivariant bundle. Then

    dim W(0) >= 550, where W(0) denotes the ordinary residue-field fibre.

In particular W cannot be locally free of rank 256 at zero. This concerns the wave sheaf, not the much larger off-shell field lattice, and does not require a flat extension. It does not exclude a singular completion or a kinetic action. It does not identify the cohomology of a separately specialized field/gauge complex with the fibre of W.

## Persistence of transverse types

Fix a nonzero null vector k and restrict W to the line p=s k. The transverse subgroup H=Spin(9) fixes this line pointwise (in the vector representation the two null-frame directions are trivial). Its central element -1 is the same as that of G=Spin(11). On the nonzero line the H-types are the traceless symmetric square 44, the three-form 84, and the gamma-traceless vector-spinor 128. The first two are central-even, the last central-odd. These types are constant: e.g. the torus in the null frame centralizes H and scales k transitively over the algebraic closure.

The pullback is a finite k[s]-module M with rational H-action. For each of the three irreducible H-modules V take the V-isotypic direct summand. Complete reducibility on finite-dimensional rational submodules gives the natural isotypic projection on M; it is k[s]-linear since the base action is trivial. Thus the summand is finite and reduction modulo s commutes with its projection. It has positive generic rank, so its localization at (s) is nonzero and Nakayama makes its residue fibre nonzero. The fibre of this pullback at zero is W(0). Hence the finite-dimensional G-representation W(0), restricted to H, contains all three types, without assuming base change for a cohomology functor.

## Cost of the three types

In B5 Dynkin coordinates with the spin label last, central parity is the parity of that label. The Weyl dimension formula gives the following exhaustive strict cutoffs:

* Central-odd, dimension <320: only the spinor 32. It restricts to two copies of the H-spinor 16, as is seen by forgetting the fifth sign in the spin weight list. No sum of such modules contains 128. The odd part therefore has dimension at least 320.
* Central-even, dimension <230: only 1, the standard 11, the adjoint 55, the traceless symmetric square 65, and the third exterior power 165. Under H the standard restricts to 9+1+1. Consequently 55 restricts to 36+2(9)+1, 65 to 44+2(9)+3(1), and 165 to 84+2(36)+9. Of this list only 65 supplies 44, and only 165 supplies 84. Any even part below 230 would need at least 65+165=230, a contradiction.

The dimension cutoffs can be checked with Python's standard library using p05_117_vertex_branching_20261208.py. The search is exhaustive because the Weyl dimension product over positive coroots is nondecreasing in every dominant Dynkin coordinate. The script uses the first multiple of each fundamental weight reaching the cutoff as an exclusive coordinate cap.

Adding the bounds gives 550. This is optimal as a test of presence of these H-types in a G-module: 65+165+(11 tensor 32 minus its Clifford trace 32) has that dimension and contains all three types. This is not an existence assertion for a sheaf with that precise vertex fibre.

## Next test

For an actual proposed polynomial extension, distinguish the base change of its wave sheaf from the kernel modulo gauge of its specialized complex. Compute the natural comparison map and its kernel/cokernel. The bound constrains the former fibre if all hypotheses above hold; it is not a count of physical zero-momentum modes.
