# Both pending top-104 singlet supports fail the strict free-deletion test

**Scope:** only (104,77,45,29,20,9) and (104,78,77,48,32,14) in the saved grid, characteristic zero. The result uses the documented strict brackets on the free quotient itself and its indexed-dual head bound. It is not a statement about nonfree deletions, homotopy closure, other supports or wave counts.

## A common spare inequality

Let d=x104>0, c=x77, h=x78 (zero in A). At height 16 the top is d singlets; at 15 the character is (d+c-h)S plus h Z, where S is the 16 and Z=3111 is the gamma-traceless vector-spinor of dimension 128. Take forward and indexed-dual first images L,R, each d copies of S by the unit-label identity. Since the top is killed by the opposite half and the vertex charges anticommute, L and R annihilate one another. If d+c-h<2d the required first images already fail. Otherwise the first-layer spare quotients Ann(R)/L and Ann(L)/R are perfectly paired, with common character B=eS+hZ, e=c-d-h and e+h=c-d.

Write G2=2200 (36) and G3=2220 (84). Each occurs once in S tensor S and S tensor Z. Let a_j,b_j be the gains on G_j from the forward and indexed-dual spare quotients, modulo the respective pure two-letter images. The two cross inequalities are

    a_2 + b_3 >= e+h,
    a_3 + b_2 >= e+h.

A vector in a compressed kernel lifts to a literal kernel by subtracting an element of S tensor L, respectively S tensor R. Apply the transversely differentiated mixed bracket to such a pair of lifts. For the YX ordering the two differentiated terms vanish by the respective literal kernel conditions of the collected charge maps. In the XY ordering one term vanishes because Ann(R) is killed by every raising letter, and the other term lands in L and is annihilated by Ann(L). The resulting gamma pairing on the label factor therefore annihilates the two compressed kernels. It descends to the perfect pairing of the spare quotients.

The G2-to-G3 intertwiner with one vector insertion is unique, the exterior wedge; its coefficient on every copy of S and on every copy of Z is nonzero. Therefore its multiplicity-factor matrix is invertible between the e+h copies, even though the two species need not have the same coefficient. The same is true in reverse by compact adjointness. In each ordering the respective kernel multiplicity dimensions sum to at most e+h. This proves the two inequalities without assuming either spare map is individually injective.

## The top costs, before the spare gains

1. **Dual pure image: at least 2d in G2 plus G3.** Both individual projections are injective on the top multiplicity. If a nonzero singlet line misses one of G2 or G3, that entire type is a two-letter relation. The archived cube rows show that its exterior multiples already fill exterior cube S, for either type. Thus all words of length at least three vanish on the line. A last nonzero indexed-dual descendant has height at least 14 and is killed by all charges, contrary to the bound of 3 for the indexed-dual head. This argument makes no assumption about the number of 128 sources.
2. **Forward pure image: at least d in G2 plus G3.** The two grade maps have no common kernel on the top multiplicity. If a line missed both, its first S image would be killed by all lowering letters, since the two-letter input is exterior square S = G2 + G3. For an anisotropic label q the differentiated same-half square gives exactness of X(q), so this entire S would have to lie in X(q) of the top. Project onto this S along a transverse-equivariant complement. From any number of singlets the fixed-q map into that copy is a multiple of q, of rank at most one. This is impossible. Only the joint lower bound d is used.
3. **Mixed composite: 2d.** It is the slot swap on S tensor S for each singlet, with invertible sign on both exterior grades. The two enlarged images from Ann(R) and Ann(L) mutually annihilate. The composite factors through Ann(R2)/L2 as in SPIN-SWAP/PARENT, so its two contributions of d add to both images, rather than being counted inside one of them.

Combining the three costs with the spare inequalities gives the necessary second-layer capacity

    g2 + g3 >= 2d + d + 2d + 2(e+h)
             = 3d + 2c.

For A, the saved layer rows give g2=d+c-x45 and g3=d+c+x45, hence capacity 2d+2c and deficit d. For B they give g2=d+c-x48 and g3=d+c, hence capacity 2d+2c-x48 and deficit d+x48. These signed deficits rule out each entire support. No integer cone enumeration, limiting ray or truncation of the coefficient ranges is involved.

## Exact signed check

audit.rs reads only the two assigned records and their truncated layer rows. It verifies signed capacity minus requirement (-1,0,0) and (-1,0,0,-1) in their respective high-layer coordinates, and binds the previously sealed cube ranks rather than repeating them. For the new one-axis check, use left Clifford multiplication by axis mask 0x04 from grade-two mask 0x03 to grade-three mask 0x07. On S the signed blade coefficient is +1. On Z insert the equivariant contractions into the auxiliary vector factor and apply nine times the gamma-traceless projector. The Rust code verifies both gamma traces are zero and gives signed dot -108 on squared norms 126 and 162. The normalized square is 4/7, matching the archived norm 276480/1920 after summing the 36 masks and seven wedge axes. The reverse on these representatives is the same dot by self-adjointness. One nonzero signed witness per species suffices because multiplicity of the vector insertion is one; no old table was recomputed.

The source hashes and receipt hashes are in inputs.sha256 and decision.sha256. No shared files, remote jobs, physical probes or other supports were touched.
