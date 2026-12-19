# Standalone 117: can transformation-coupled auxiliaries repair the kinetic?

**No, for finite regular modifications carrying the archived strict symmetries on a free genuine gauge quotient on the nonzero-null normal trait.** There is no minimum admissible size in that class. This does not depend on putting the old and new transformations in block-triangular form. The result concerns the simultaneous requirements of the original single 256-dimensional physical kernel, a nonzero ordinary first normal on it, and an equivariant reciprocal kinetic. It does not rule out the selected wave representation.

### Which couplings were tested?

Use the actual [selected F, parity-shifted S, D at both momenta](../p05_117_kinetic_test_20261209/README.md), not a compact character in their place. The trait parameter is δ=−p²/4 in the archived normalization; p↦−p fixes it. All ranks are ordinary ranks, and the dual is graded linear, not Hermitian. We work in characteristic zero and can extend the residue coefficients to a splitting field without changing ranks or normal orders.

The [generic inventory](inventory/README.md) gives two even reciprocal forms and no odd self-intertwiner on the single selected 117. In the full archived 117 bin there are 50 even maps from the marked copy to that bin, including 48 to its generic complement, and 650 even reciprocal forms on the bin. Allowed direct even cross terms must match the transported 560 sheet and its relative parity. Sharing a compact 128 is not enough. This is the complete inventory on these specified generic modules, not a classification of all auxiliary lattices. Generic splitting never licenses integral splitting. The [extension equations](extensions/README.md) give actual constraints on nonsplit transformations; the obstruction below applies even without an extension presentation.

### The test that decides all sizes

Let T=ab for the actual radical labels 0 and 15. On a normal trait they obey T²=κδT for κ a unit. For any candidate lattice M let r(M) be the residue rank of T. The two saturated integral eigensublattices of T have sum of index length r(M). Indeed Tx≡0 modulo δ means x decomposes as x−Tx/(κδ) and Tx/(κδ) in the two lattices. For a generically invertible Ward map D':M→N the indices on the source and target give

    ord(det D') = 2l + r(N) − r(M),       l in 256 Z≥0.

Here l is the length of either eigenlattice cokernel. The compact exchange interchanges them, and every residue layer carries the active Mat256. For a one-crossing physical equation map with 256 simple normal factors, either eigenlattice cokernel embeds in coker D', so l is 0 or 256: the signed rank difference can only be +256 or −256. Changing the transformation law may change the sign; it cannot change it to zero. [Full proof and mutation checks](theorem/index-audit.md).

Apply the same formula directly to the **modified kinetic** K, not to an assumed auxiliary Schur complement. Its target is the opposite field dual. Opposite transport and graded reversal preserve the null product rank since ba=−ab there. Thus every generically nonsingular K has determinant order divisible by 512. This independently recovers the [archived unramified determinant congruence](../p05_full32_unramified_fock_ward-20261203.md); the eigenlattice formula also gives the signed correction for a nondual target.

If exactly the original active-simple wave survives, reciprocity identifies the residue cokernel with its opposite dual. A nonzero physical first normal is an isomorphism on this simple. Eliminating the unit pivots then leaves δ times an invertible 256-dimensional block: the determinant order must be **256**, not 0 modulo 512. This rules out an identically singular K as well. In fact if exactly this kernel survives, all 256 positive Smith orders must coincide, and their common order must be even. The alternative of a free generic cokernel of dimension 256 is impossible for the full generic 32-charge algebra. [All normal orders](theorem/higher-normal.md). No existence result for order two is inferred.

### One coupled construction from the actual maps

To test that this is not a disguised direct-sum argument, form the coinduced field H=Hom(B,F) from the full regular 32-charge algebra B and the actual selected F. Set j(f)(c)=cf, and form the equation pushout (H⊕S)/{(jf,−Df)}. The modified equation sends h to [h,0]. The physical subpresentation is the original one; the auxiliary quotient equation is a unit, but its field transformations **cannot** split off even at null. After active Morita reduction the selected multiplicity is 286720, not divisible by 65536 as it would have to be for a summand of the cofree module. The enlarged generic representation is not claimed to consist solely of the original copy.

This marked modification has precisely the old 256-dimensional null kernel and its **equation** first normal still has rank 256. Its two null ordered-product ranks are respectively 78,812,993,478,983,680 and 78,812,993,478,983,424. It is not a reciprocal kinetic with that response. These are exact factored ranks, not a dense expansion: the first follows from four rightmost PBW states per block, the second independently by a graph intersection and by the two eigenindices. The −256 sign here is for this explicit construction only. [Independent construction and rank audit](coinduction/audit.md), [coefficientwise Rust control](coinduction/control/README.md), [source-bound calculation](trait-receipt.json). No old physical rows were replayed.

### Boundary of the decision

329,273 is dim(W/C) for the matched vertex image; 583 is ordinary origin field cohomology; 256 counts the selected wave at nonzero null momentum. No selected raw origin cohomology was assigned. A local proposal satisfying the hypotheses would have to pass this trait test, so failure there suffices. If an alternative uses differential gauge identities so its kinetic does not descend to a finite free strict off-shell Ward map on this trait, trace that specific failure and compute the induced physical first normal on its cohomology. The failure of a hypothesis is not evidence that such an alternative works.

To verify the package use shasum -a 256 -c PACKAGE.sha256 in this directory. trait-check.rs uses only the Rust standard library and the system SHA-256 reader; compile with rustc --edition=2021 and run from here. Each control folder includes the exact output and local checksums.
