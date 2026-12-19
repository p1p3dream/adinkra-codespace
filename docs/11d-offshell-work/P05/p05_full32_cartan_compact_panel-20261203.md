# Cartan restriction at null: the physical sector has a 6 by 10 boundary matrix

**Decision.** The [radical-count-three reduction](p05_full32_cartan_physical_null_reduction-20261203.md) need not enumerate its raw 146,644,992-dimensional space at ghost number three. After taking the actual compact multiplicity of the active simple, the Cartan complex in ghost numbers 2,3,4 has dimensions **10, 6, 0**. Every degree-three vector in this sector is closed. It does **not** follow that those vectors are boundaries. The first decisive check is row rank six of the incoming matrix. No matrix rank is inferred from the dimensions.

## Why this projection preserves the physical question

The active-variable exterior factor at null is the regular Clifford space for sixteen generators: the active spacetime operators are creation plus contraction, and their words on the vacuum form a basis. Under the compact Spin(9) rotations the factor is End(S) with diagonal spin action, S of dimension 256. Removing the *left* active simple therefore leaves the *right* spin representation S dual, not a trivial 256-dimensional spectator. Equivalently use the compact action on Hom_Cl(S,-), with grading shifts when moving the differential across S. The residual harmonic decomposition counts both parities. This construction is independent of the Witt vacuum chosen for explicit matrix coordinates. Matrix-algebra multiplicity and compact invariants are exact, so both operations commute with taking cohomology. The one-dimensional physical source multiplicity is compact trivial: the connected group Spin(9) has no nontrivial characters. The radical count is preserved by the active charges and the physical source lies in count three.

Write U for the spin representation of Spin(9) of dimension 16 and V for its nine-dimensional vector. At ghost j and radical lambda degree r count the scalar in
[
 B_{j-r,r}\otimes\Lambda^{3-r}U\otimes S^* .
]
With doubled spin weights the character of S is the product of the eight factors exp(mu/2)+exp(-mu/2), one per opposite pair of weights of U. Its dimension is 256. Its dual has the same character.

## Independent coefficient characters and counts

As in the [off-shell rank check](p05_full32_cartan_restriction_rank-20261203.md), the total degree-j Cartan coefficient module is the B5 highest-weight representation of weight j omega_5. Single out the first coordinate as the boost. For 0<=r<=min(3,j), restriction to the B4 compact torus gives the virtual character
[
 [B_{j-r,r}]=\sum_{i=0}^r(-1)^i [\operatorname{Sym}^{r-i}V]\,[V_{(j/2+1)^i,(j/2)^{4-i}}].
]
The subscript lists the four orthogonal highest-weight coordinates, not Dynkin labels. To derive the formula, separate the nine positive B5 roots outside B4 (e1 and e1±e_i). Their inverse denominator contributes the symmetric powers of V at successive boost losses. Choosing coordinate i+1 of the shifted highest weight for the first coordinate has sign (-1)^i, loss i, and produces the indicated remaining shifted B4 weight. Negative choices have loss at least j+5 and do not enter. This reproduces each raw coefficient dimension in the earlier reduction. For the gravitational ring the calculation instead uses symmetric powers of the two spinors and the bound resolution numerator through degree four: subtract the vector at degree two and add the vector and two-form at degree four. No Cartan differential is imported from that resolution.

| Ghost | Cartan multiplicities by r | Gravitational multiplicities by r |
|---|---|---|
| 1 | 3, 2 | 3, 2 |
| 2 | 4, 5, 1 | 6, 8, 2 |
| 3 | 2, 3, 1, 0 | 8, 12, 5, 1 |
| 4 | 0, 0, 0, 0 | 7, 11, 6, 0 |

The [checker](../../../scripts/offshell11/p05_full32_cartan_compact_panel.py) evaluates finite Weyl alternating sums in integer weight multiplicities; the [receipt](p05_full32_cartan_compact_panel-20261203.json) includes raw Cartan dimensions as a separate check. The gravitational 16 and 26 totals independently match the archived [actual field calculation](../../scalar-superfield-pure-spinor-raw-n8-m2-fixed-hit-20261201.md).

## Rank decision, not a character guess

The Cartan differential on this sector has diagonal active blocks and blocks raising r by one. A verified nonzero 6-minor on ten genuine source columns proves that the restriction kills the entire source physical multiplet. If the rank is smaller, test the restricted gravitational cycle modulo the actual image. One can use the rank of the span of that image with the restricted gravitational cycles rather than expanding the finite comparison circuit for A234. Evaluation rows must be on the Cartan cone; a defect on a gravitational-only evaluation point is not a detector in B. Even with certified injectivity on the physical source, no claim of target surjectivity or measure descent follows.
