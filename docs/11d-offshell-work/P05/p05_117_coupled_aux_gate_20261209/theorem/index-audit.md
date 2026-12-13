# Independent trait index audit

**Pass.** Let O be the normal DVR with parameter δ and fraction field F. Assume T²=κδT on a finite free lattice M, with κ an O-unit, and T an integral operator. Put M_j=M∩ker_F(T−jκδ). On M_0 and M_1, T has image in δM, so T mod δ descends from M/(M_0+M_1). Conversely if Tx=δy, cancel δ in T²x=κδTx to obtain Ty=κδy. Then y/κ belongs to M_1 and x−y/κ to M_0. Thus the map identifies the quotient with im(T mod δ), of O-length r(M). In particular it is killed by δ. No splitting of the lattice into eigenlattices is assumed; only the generic eigenspaces split.

If D:F_latt→S_latt is an integral intertwiner and a generic isomorphism, the eigenlattice sums map into each other and all maps on lattices are injective, with finite-length cokernels. Write l_j=length(S_j/D F_j). For the inclusion D(F_0+F_1)⊂D F_latt⊂S_latt the total index is length(coker D)+r(F_latt). For D(F_0+F_1)⊂S_0+S_1⊂S_latt it is l_0+l_1+r(S_latt). This proves the proposed signed correction. Both eigenlattices in each sum meet in zero.

The compact swap on each lattice carries T to κδ−T. If D respects these swaps (an intertwining identity is enough), it identifies the two finite-length cokernels, so l_0=l_1. The active generators must commute with T integrally and D must intertwine them; then each eigenlattice cokernel has the active action. Each successive δ-adic quotient is a module over the reduced split Mat₂₅₆, so each l_j is a multiple of 256. One does not need a split matrix algebra over the whole DVR. It is not enough to know the active action or the swap just on physical cohomology.

On an opposite Ward Hessian, opposite label transport carries the chosen ordered pair to scalar multiples in the same or opposite order. Hence it preserves the rank of the null product. The graded dual reverses order up to sign and T'_0=−T_0, so r(S_latt)=r(F_latt) for the opposite field-dual target. The determinant order is precisely 2l_0, in 512 Z≥0. This includes all finite Smith orders and arbitrary mixing of auxiliaries within the stated regular equivariant lattices. The claim is only divisibility; a generically invertible Hessian that is null-invertible has order zero.

If the Hessian is generically singular, its determinant is identically zero, not a finite order satisfying an ordinary congruence; the finite-length proof does not apply. But for square lattices with exactly the single 256-dimensional physical kernel and a nonzero physical first normal, reciprocity identifies the cokernel with the opposite physical dual, and simplicity makes that first-normal map an isomorphism. After eliminating the invertible block, the residual 256×256 Schur complement is δ times a unit matrix. The required order is **exactly 256**, not just at least 256, so neither an identically zero determinant nor any multiple of 512 supplies that physical condition.

## Mutation checks

* Dropping compact exchange permits the two-dimensional example in README.md: T=diag(δ,0) on both lattices, D=diag(δ,1), r=0 on both, and eigenindices 0 and 1. The exact index formula still holds but its parity conclusion fails. Tensoring by an active simple scales the failure to order 256.
* Dropping the unit condition can break the quotient formula in a lattice that does not split integrally: for κ=δ take T=[[δ²,δ],[0,0]] on O². Then r(M)=0, whereas the eigenlattice sum is spanned by (1,0) and (−1,δ) and has index one. This is the failure of division by κ in the kernel calculation.

No physical or prior numerical replays.
