# Do null rotations preserve the physical submodule?

The [literal radical certificate](p05_full32_cartan_literal_radical_class-20261203.md) finds the physical radical cycle is a boundary, with an explicit primitive. This proves that the distinguished ordinary 256-state subspace is a simple module for the full supertranslation algebra at the fixed nonzero null momentum. The whole ideal cohomology is larger. To transport the subspace over a null orbit by Lorentz covariance, the rest of its stabilizer must preserve it too. Compact Spin(9) is built into the physical multiplicity; the remaining generators are the nine null rotations.

## Remove the active-corner commutator before doing linear algebra

For a pinned null rotation N, use [N,Q_a] = C_{aμ} R_μ and write G_{ab} = {Q_a,Q_b} for the nondegenerate active charge matrix. The radical charges anticommute with all active charges. Define the even operator
[
T = \sum_{a,b,μ} C_{aμ}(G^{-1})^{ab} R_μ Q_b,qquad N'=N-T .
]
Directly, [R_μ Q_b,Q_c] = R_μ G_{bc}. Hence N' commutes with every active charge on cochains, as well as with the null differential. No choice of Witt corner changes this calculation. On the distinguished physical submodule T acts trivially in cohomology by the literal radical result. Thus N and N' induce the same action there. This does not assume trivial radical action elsewhere.

Verify in the component convention that N replaces one radical variable with an active one; the correction term lowers radical count by one as well. At count two the prospective output has the compact type of the nine-vector. In the Cartan complex its character counts at ghosts zero through four are 1,9,15,6,0. These follow by inserting the vector, in place of the spinor, in the [count-two character checker](../../../scripts/offshell11/p05_full32_cartan_radical_target.py). They are not differential ranks.

On the ordinary finite-spin massless wave the null rotations act trivially modulo gauge. Bind that assertion to the actual source representative by solving dw=N'X in the gravitational complex, not only in the quotient. Use db=πX from the preceding physical test. The Cartan obstruction is z_N=πw−N'b: the minus sign is essential because N' is even. For a lift t of b, the ideal representative Y=X−dt satisfies N'Y=d(w−N't). Test z_N modulo actual Cartan degree-one boundaries. A zero result for the packaged vector action would establish stabilizer preservation, not a polynomial off-shell extension or a local projector. A nonzero result would obstruct covariance of this distinguished lift, not the already proven simple supertranslation submodule.
