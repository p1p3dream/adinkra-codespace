# Independent arithmetic and scope checks

The input bank, 93-file signed witness package, and native gamma bytes are shared with the earlier controls. No new physical row was evaluated. roots.sh and audit.sh check the input manifests before their respective Rust calculations.

**Alternative to trace averaging.** audit.rs checks the Clifford relations of the nine transverse vector labels: label 0 squares to one and is unpaired, the isotropic pairs are (i,i+5), i=2..5. An initial metric check wrongly paired 0 with 5 and stopped before use; the bound now excludes 0 explicitly. The code constructs the reversed signed spin word, equivalent up to a central scalar, and expands the opposite-order nested commutators by four matrix products. For short roots sum over i=2..5 with X=J_(i,0), Y=J_(i+5,0). For long roots sum over 2≤i<j≤5 with X=J_(i,j), Y=J_(i+5,j+5). Each term is

    Y X A - Y A X - X A Y + A X Y.

Every summand preserves the ambient low kernel. No Reynolds formula is required: for each of the 44 summed outputs the program recovers coefficients via private matrix entries, requires exact integer division and reassembles the entire sparse matrix over the integers. This proves the output is in the 22-column bank. The shorter and longer sums have 182 and 146 nonzero expansion coefficients respectively.

The verifier reads the earlier final logs, rather than the joined table. It evaluates 63 rows (21 original and their two pullbacks), checks the exact identity direction modulo both primes, and takes fixed columns 0 through 20. The ordered minors in audit.log have determinants **45893 modulo 65521 and 32986 modulo 65537**. The tags 0 and 1 denote short and long sums. Duplicating a row kills the determinant, and changing a coefficient breaks the identity check. These are separate witnesses, not expected to reproduce the forward pivot sequence.

**Representation check.** character.rs computes the X character as (vector minus 1) times spinor, forms the difference character of End(X), and multiplies by the signed B4 Weyl denominator. Strict dominant coefficients give 16 types and 22 copies, with Weyl dimensions summing to 16384. The independent A3 denominator with full torus zero gives 22 invariant dimensions. Every type uses only the four exterior generators of README section 3, and the trivial type occurs once. The argument for a fixed vector in each type is essential; equality of the two counts alone would not prove it.

**Moving spaces.** Equivalently, if a proper Laurent multiplicity space contained the lifted tensor, choose a nonzero covector annihilating that space. Multiply by a power of t until integral with nonzero reduction. Contracting it with the normalized tensor would vanish identically, yet its reduction is the nonzero covector transported by the perfect seed times c. This checks the determinant argument without specializing a moving basis.

Reproduce only these algebra checks with sh roots.sh and sh audit.sh; for the character run rustc --edition=2021 -O -C overflow-checks=yes character.rs -o /tmp/character117-check and compare its stdout with character.log.
