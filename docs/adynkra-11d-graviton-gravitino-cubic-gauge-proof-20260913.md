# Covariant h psi psi on-shell gauge benchmark

The producer expands the torsion-free covariant Rarita-Schwinger density
specified in the contract, retaining both inverse-vielbein and spin-
connection terms, with the proper two-fermion transpose subtraction.
The calculation concerns relative terms, not the overall cubic coupling.

## Complete physical inputs

Use p=(-1,1,0,...), k=(0,0,1,i,0,...), r=-p-k contravariantly, as in the
bound complex frame. The physical right gravitino is the bound complete
128-dimensional basis at r, stored with denominator8.

For the graviton at k, a transverse quotient is spanned by coordinate axes
0,1,4,...,10. The symmetric traceless tensors have dimension44. Use all36
symmetric off-diagonal tensors and eight diagonals with h_aa=1,
h_(10,10)=-eta_aa for a=0,1,4,...,9. These tensors are visibly independent,
transverse, and traceless, hence complete. The trace is also checked by the
producer. The left pure-gauge gravitino is p_mu epsilon for all32 spinors.

## Exact coefficient identity

Let x be the density/inverse-vielbein contribution and y the spin-connection
contribution, with the common scale8 from the vertex and8 from the right
physical gravitino left intact. All180224 complex rows satisfy x+y=0.
There are1568 nonzero x rows, so omitting the spin connection is detected.
The norm of x is917504, its dot product with y is-917504, and each column's
largest real or imaginary component is64.

Gamma words use the bound signed-permutation Clifford matrices. Repeated
indices within Gamma^{mu nu rho} and Gamma^{ab} are suppressed, but
contractions between the two words are retained. The full ordered
spin-connection index sum is reduced using its antisymmetry, not by
incorrectly requiring all five indices to be distinct.

All arithmetic is exact integer complex arithmetic on the GPU. For each
ordered vertex entry, at most11 derivative-index choices and two graviton
entries contribute with coefficients bounded by the displayed factors4
and2. The resulting matrix contraction and norm sums fit their respective
32-bit and64-bit integer accumulators. No floating-point fit is involved.

Memcheck, synccheck, normal execution and replay pass and agree on the
payload f0c4674e5203a8e4c4814c1edd559fe9ad46d61b79ccffececb7566167f213a4.
Normal and replay executions each took0.188 seconds.

## Extension and limits

The expanded covariant density is Lorentz covariant. The existing generic
noncollinear complex-null orbit argument therefore extends this complete
physical gauge test to that orbit. Exceptional zero-momentum fibers are
not covered by the argument.

This is a known covariant Rarita-Schwinger benchmark. It does not fix its
overall normalization relative to the existing hAA and Pauli vertices.
It does not verify the remaining h,A,psi or h,h,psi supersymmetry sectors,
the three-fermion sector, nonlinear transformations, or an off-shell
completion. Reference benchmark: Becker et al., section2.1, equation2.1,
https://arxiv.org/pdf/1709.07024. Paper-specific spinor phases are not assumed.
