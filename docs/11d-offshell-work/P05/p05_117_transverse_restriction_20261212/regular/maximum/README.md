# Sharp transverse symmetry bounds for an irreducible charge quotient

For a one-copy quotient of the [transverse 117](../../README.md) with its **inherited** transverse transformations, the largest possible connected reductive stabilizer has dimension **21**. The [Spin(7) construction](../spin7/README.md) attains it. The same bound holds for compact connected rotations on complexifying the representation and choosing a compact form. A larger connected *nonreductive* algebraic stabilizer is possible: its sharp bound is **23**. Neither bound is a claim about all off-shell presentations.

## Why the problem is a line stabilizer

Over the pinned generic field the 32 charges generate a full matrix algebra with one simple of dimension 65,536. The transverse parent has multiplicity N of dimension 128. Every generically charge-simple quotient is a quotient by the simple factor times a multiplicity hyperplane. Inherited rotation stability is exactly preservation of its annihilator line in N* = X, not pointwise fixation of a vector. This follows because the spin implementer on the simple charge factor already preserves every charge subspace. The [matched quotient argument](../quotient/README.md) preserves all 256 states for any such hyperplane because the removed subpair is invertible by [wave minimality](../gl4/README.md).

We can bound the dimension after extension to an algebraically closed characteristic-zero field; this also bounds subgroups and moving hyperplanes over the original generic field. The split rational examples below descend using the even-word matrix units of the Spin(7) construction. They give regular inherited actions of constant stabilizers on saturated intersections and their quotients, not a regular projection on the parent.

## Reductive upper bound

Let L be a connected reductive subgroup of the transverse Spin(9) preserving a line. Its rank is at most four.

* If rank is at most three, dimension is at most 21. A rank-three semisimple root system has at most 18 roots (B3 and C3). A central torus cannot improve the bound. The finite Cartan check in bounds.rs gives this number without choosing an embedding.
* If rank is four, conjugate a maximal torus of L to the ambient maximal torus. The preserved line has a weight μ of X. All four coordinates are half-integral and nonzero: X has character (nine-vector minus the trivial line) times the 16-spinor. Because L contains this torus, its nonzero root spaces are ambient root spaces and occur in opposite pairs. Both root operators must annihilate the line since their weights shift μ. Their bracket forces μ to vanish on that coroot. No short root is possible, and for each unordered coordinate pair at most one of the two long-root pairs can be perpendicular to μ. Thus dim L ≤ 4 + 2 × 6 = 16. This works in repeated weight spaces as well.

The rational Spin(7)-type example has dimension 21 and attains the reductive bound. For compact groups the complexified Lie algebra is reductive, and a compact form of this example can be conjugated into a chosen maximal compact subgroup of the complex transverse group, transporting the line with it. This comparison does not assert that a given split rational matrix is unitary. The result is a maximum dimension, not a uniqueness claim.

## All connected algebraic stabilizers

In doubled orthogonal coordinates the highest weight of X is (3,1,1,1). The highest line has projective orbit of dimension 13: of the sixteen positive B4 roots, precisely the three differences among the last three coordinates are perpendicular. The other thirteen negative roots give nonzero independent tangent directions by their root strings. Thus its stabilizer has dimension 36 - 13 = 23. It contains a Borel and has a nontrivial unipotent radical.

No line can have a smaller orbit. The translates of a nonzero vector span the irreducible X. Some translate has nonzero highest component. Taking its projective limit along a strictly dominant cocharacter gives the highest line. The tangent rank cannot increase in this limit: use the matrix with columns the infinitesimal generator images of the vector and the vector itself, whose rank minus one is the projective orbit dimension. A nonzero minor in the limit is already nonzero generically. Thus 23 is the sharp bound, not a proposed compact symmetry of that dimension.

Mask 255 in the signed creator frame realizes the upper bound, and mask 0 realizes the opposite line. Use the kernel of evaluation at the chosen mask in X*, or the complement of the corresponding single-mask number projector on the coevaluation seed. This yields a second explicit generically irreducible charge quotient with the original wave. It is not a counterexample to the Spin(9) obstruction.

See [independent checks](AUDIT.md). No physical evaluations were needed.
