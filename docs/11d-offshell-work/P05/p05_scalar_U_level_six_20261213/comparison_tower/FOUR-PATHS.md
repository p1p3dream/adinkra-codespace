# Height 15: four paths through the two-form

Use [MIX15](MIX15.md) and its origin notation in the strict
free-deletion problem. Assume a single S at the height-15 top
and only form types in W1. Write u_j for their multiplicities,
b for the **actual** S count in W2 and e = sum u_j - 7. Then

    actual W3(G2) >= 3 + b - e.

This argument uses Sol's four-path test; it does not assume that
a mixed swap rank is the rank of the first image.

## Forward and dual spaces

By [RHO15](RHO15.md) and [LONGITUDINAL44](LONGITUDINAL44.md),
L=X W0 has grades 023, R=D W0* grades 0234, D=Y^t. These are
one each. L annihilates R. The forward space X M, M=X W1,
has at least **three** G2 copies, not just two: the E row
(-9,-10,-1) and the two Y rows in [FREE-51809](FREE-51809.md)
have joint rank three. No primitivity is requested here.

Every equivariant copy z:S -> W2* gives a G2 map by restricting
D on S times z(S) to the two-form summand. All these maps land
in Ann(X M): Y X M is in P=X L=Alt3 S, which has no S. We bound
the kernel on the b-dimensional space of copies. For a kernel
element write

    K(b',s) = X^t(b') z(s).

This lands in Ann L by the same absence of S in P. Its projection
to Ann L / R costs at most e parameters since each form appears
once in S times S. It suffices to prove that K valued entirely
in R implies z=0. No complement to R is assumed canonical.

## Testing all of R

Use the nonzero 3333 head component of the dual top from RHO15,
with the [eleven entries and signs](ten_mix15_g2.log) of MIX15.
Apply X^t(b') to the zero G2 map. It anticommutes past D.
Identify the bivector input by the skew matrix G=gamma_4 gamma_5
in the four-bit model. For a length-ten residual mask, delete
two slots a,c in order from the length-twelve head tensor with
last spin index f. The four coefficients, up to fixed nonzero
column normalizations and a common sign, are the signed sums

    sum_{|I|=j} B(G a, gamma^I b') B(f, gamma_I c),  j=0,2,3,4.

Indeed the first pairing projects the K input to grade j after
coupling the deleted letter to z by G. The second evaluates the
corresponding R_j inside D of the top dual on the other deleted
letter. These intertwiners are unique by the blade decomposition.
The antisymmetry is the deletion sign on the head, not a second
projection of K. Blade products are exterior means; raise a null
axis by twice its mate, with the order retained. B pairs opposite
masks with sign (-1)^popcount(mask AND 10).

For (mask,b') = (28656,0),(30696,0),(31720,1),(32488,3):

      0   4   4  -24
      0  -4  12    8
      0  -4   4    0
     -8   0   0    8

The [permutation reader](ten_sol4a.rs) gives [these rows](ten_sol4a.log);
unit null scale or unsigned deletion changes the entries. The
[second reader](ten_sol_spectral.rs) reverses the deletion convention
and computes the same contractions as 16 times the spin-pairing
matrix elements of the spectral projections of sum gamma_i tensor
gamma^i, eigenvalues 9,-7,5,-3,1. The factor 16 is the squared
blade norm in the compact orthonormal frame. It checks the
annihilating polynomial on all basis pairs and [finds determinant
-8192](ten_sol_spectral.log). The earlier ten_sol4 stopped during
a deliberately wrong-metric control with fractional entries;
ten_sol4a clears its denominators. Only the completed tests count.

## Removing the remaining kernel

Thus K=0, or z in Ann M. Apply the indexed raise E*_h to the
zero D map on a fixed G2 input. The commutator is X^t-type,
hence vanishes on z. By height and Schur, E*_h z(s) is a common
scalar times gamma_h s in the top dual. In an orthonormal frame
take h outside the two axes of the bivector. The remaining D
input is then a nonzero grade-three blade, detected by R3.
The common scalar vanishes.

As in [FREE-62807](FREE-62807.md), X^t and all indexed raises
now kill z, so only the length-ten positive reading at head
height three is possible. Missing the occupied G2 slot forces
zero by [the full column tests](ten_s10.log), 615 and 62.
This proves the kernel bound and the stated sum by perfect
pairing. It applies even when e>0, with no assumption that an
extra grade-2 path has the same reading as the path in R.

At [62807](ten_wall62807.log), b=4+1=5 and e=0. The two-form
capacity is 5+0+2=7 against eight required. Generally the
first parent adds one S from the top and the only G2 parents
are u1 and u3. Thus the search row is

    raw12(G2) + u1 + u3 + sum u_j >= raw13(S) + 11.

It is waived for possible nonform parents at 14.
