# Primitive scalar PBW non-null test

Input: the bound primitive exterior degree16 scalar, not an ordered word.
Use the minimal65536-dimensional Clifford module at canonical p=e0. With
C[a,31-a]=c_a and Gamma0 diagonal chi_a, set m_a=-c_a chi_a,
D_a=2m_a annihilation_a and D_(31-a)=creation_a for0<=a<16.
This gives {D_a,D_b}=2(C Gamma0)_ab.

For a selected complementary pair, the antisymmetrized product is
m_a(1-2N_a), not2m_a(1-N_a). Reorder each exterior mask into paired order
with its full permutation sign. Distinct pairs anticommute, so the PBW
image factors into these paired antisymmetrizations and single generators.
Validate the defining Clifford relations, and compare two complete matrix
assemblies, one using a parity-mask formula and one sequential Fock action.

Group all65536 Fock states by their five Cartan weights. The scalar has
weight zero and its Clifford image is block diagonal in these weights.
Retain every state and every block, not just a highest-weight sample.
All construction and rank arithmetic runs on the GPU with exact integers.
Use a demonstrated integer bound before accumulation, and export the full
integer blocks plus modular ranks. A modular full-rank block certifies
characteristic-zero full rank. A deficient modular rank is only a lower
bound on characteristic-zero rank, not an exact kernel certificate.

A non-null test does not decide null-supported solutions or combinations
with other invariant operators. No local reduction or irreducibility claim
is authorized by this experiment alone.
