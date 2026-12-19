# Three 4420-led supports are excluded by the first transverse jet

Scope: only grid supports (22,21,19,18,7,1), (22,21,19,18,9,8), and (22,21,19,18,11,8). All are excluded under the archived strict Spin(11)-equivariant free-deletion hypotheses and hook cones. This does not test nonfree quotients, closure modulo equations, any other support, or any wave module.

## Bind the three faces

On every archived hook generator of these three supports the first four counts equal t. A full support has t>0. The height-12 layer is exactly t copies of T=4420. The spinor minuscule rule decomposes S tensor T, in order, into

    0:3311, 1:3331, 2:5311, 3:5331, 4:5511, 5:5531.

Thus 5531 really is the final first-descendant type, not an assumed isolated channel. At height 11 the multiplicities on these six types, minus t, are respectively

    A [0,0,0,0,0,0],
    B [x9,0,0,0,0,0],
    C [x11,-x11,0,0,0,0].

The Rust support checker verifies these identities on every saved ray, using the actual high-layer columns. Other types at height 11 cannot receive the first charge on this pure top.

## Certify the needed gamma blocks despite the free graph parameters

For the compact gammas on the letter S, define b_ij as the sum of squared norms of the block from type j to type i of gamma_a tensor I. The matrix is symmetric, entrywise nonnegative. A possible off-diagonal edge differs by one vector coordinate in ordinary units, and loops are allowed. From sum of gamma squares and the tensor Casimir,

    sum_j b_ij = 9 dim_i,
    sum_j (c_j - c_i)b_ij = 4(9+c_T-c_i)dim_i.

Indeed gamma conjugation has eigenvalue 9 on the scalar and 5 on the spin bivector, hence 5 on the cross term of the tensor Casimir. These equations hold before deciding which possible edges are actually present.

The minuscule sizes are (432,768,2560,5040,4928,12672), Casimirs are (25,30,36,41,45,50), and c_T=36. There are seven possible off-diagonal edges. The two exact moment equations leave two free edge values a=b_23 and b=b_45. No assumed coupling or value for either is needed. For clarity, three nonnegative entries of the exact affine table give

    0 <= b_01 = 25344-a-b,
    0 <= b_00 = (-143856+6(a+b))/11,
    0 <= b_22 = (3110400-144a-100b)/99.

Thus 23976 <= a+b <= 25344 and 7776 <= b <= 25344 (using a>=0). The affine rows then force

    b_02 >= 2520,
    b_13 >= 46080/11,
    b_24 >= 4320,
    b_35 >= 14080,
    b_45 >= 7776,
    b_11 >= 8064/11.

The connected path is 0-2-4-5-3-1, with a loop at 1. Even after deleting vertex 0, the path still connects all five remaining vertices. flow.rs derives the table by exact rational elimination and gives an independent feasible-polygon bound; no numerical gamma zero or value for a free parameter was used.

## Strict consequences

Let A_i,D_i be the two kernel multiplicity spaces for each first-letter channel from the pure top. By the mixed derivative, A_i annihilates D_j and A_j annihilates D_i on each nonzero block; a loop implies the same on its own two spaces. If the surplus at i is delta_i, the two kernel dimensions sum to at least t-delta_i. Where surplus is zero, a positive loop makes the two spaces exact annihilators. Along a nonzero edge to another zero-surplus vertex, each neighbour space lies in the corresponding old one, and the dimension sum forces equality. This argument allows arbitrary mixing of the multiplicity lines.

* C fails at the positive 3331 loop: the required sum is at least t+x11 but annihilation bounds it by t.
* A has a common pair of annihilator spaces on all six vertices. Since t>0, one side contains a top multiplicity line killed in every first-letter channel, contradicting the anisotropic single-charge injection.
* B has the same common pair on vertices 1 through 5, so one side has a top multiplicity line whose only possible first image is 3311. The transverse torus (1,1,0,0) attains maximum 8 on 4420 but only 6 on 3311, in doubled units. Opposite spin weights (1,-1,1,1) and (-1,1,-1,-1) are both torus-fixed and pair nontrivially. A suitable sum gives a torus-fixed anisotropic charge. It must kill a top vector of height 8 on this multiplicity line, contradicting single-charge injection on that side. The dual version has the same maxima by self-duality.

This is a complete first-layer exclusion of the three supports, with no need for a second-layer or physical computation. The source and audit hashes are in inputs.sha256 and decision.sha256.
