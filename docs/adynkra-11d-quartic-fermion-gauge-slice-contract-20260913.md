# Quartic-fermion Noether gauge-slice diagnostic

## Purpose and bounded scope

Determine the exact surviving coefficient space in a three-term quartic
ansatz before launching the larger unrestricted off-shell Noether test.
This is a necessary gauge-slice test, not full quartic invariance.

Use a differentiated gravitino mode with p=e0 and vector component0,
all32 spinors. The other two gravitini have zero momentum and range over
all61776 sorted antisymmetric component pairs. Use all32 supersymmetry
parameters with momentum-p. Thus there are32*32*61776=63,258,624 rows.
The differentiated mode is pure gauge for the free RS operator, so terms
from any quadratic-fermion correction to delta psi times the free Euler
operator vanish on this slice. No candidate delta psi2 needs to be assumed.

## Quartic ansatz, using already exported factors

Let J4, C72, G4 and G2 have their previous bound meanings, and let M_F[i,j]
be the canonical i<j coefficient of the antisymmetric Mhat(F) matrix.
The three action polynomials are

 T = J4^T C72 /576,
 W = J4^T G4 /16,
 X = sum_F (psi^T Mhat(F) psi) (G2_F[psi,psi]) /16.

Seek S4=x T+y W+z X. T is the stationary-connection torsion term. W is
the connection-bilinear insertion in the RS action. X is the flux-bilinear
insertion in the Pauli action. Their linear independence is not assumed.
This ansatz is not declared complete among all Lorentz-scalar quartics.

For epsilon spinor a, differentiated spinor i (both vector0) and constant
pair j<k, define the oriented three-pairing sums

 QT = J4_ai.C_jk - J4_aj.C_ik + J4_ak.C_ij,
 QW = [J4_ai.G4_jk+G4_ai.J4_jk] - [aj,ik] + [ak,ij],
 QX = [M_ai.G2_jk+G2_ai.M_jk] - [aj,ik] + [ak,ij].

All pairs are oriented with antisymmetric sign; repeated indices give0.
The contact variations from delta psi=2 partial epsilon are respectively
-QT/144, -QW/8 and-QX/4. The first expression uses the verified symmetry
of J4^T C72. Do not lose that factor of two or confuse pair-polynomial
coefficients with four-Grassmann coefficients.

## Cubic source variation on this slice

The variation assigned to the differentiated fermion has zero bosonic and
remaining-fermion momenta, hence zero derivative vertex. For each constant
fermion variation the bosonic momentum is-p. Define V16_(i,j;field) as
16 times the h/A cubic coefficient with differentiated left fermion i and
constant right fermion j. Then

 B16_(a,i,jk) = sum_field [BF_(a,field,k) V16_(i,j;field)
                         -BF_(a,field,j) V16_(i,k;field)].

For the metric field h_xy, the free-derivative inverse-vielbein terms
cancel on this pure-gauge fermion. The spin-connection term gives

 V16_hxy = 2 [1_(y>0) J4_(x,0y) + 1_(x!=y and x>0) J4_(y,0x)]_(i,j).

For a three-form not containing0, V16_Aabc=-4 Mhat(F_0abc)_(i,j).
Three-forms containing0 give zero. These formulas should be joined to the
full covariant cubic vertex, not assumed solely from physical amplitudes.

The necessary identity, multiplied by144, is

 x QT +18 y QW +36 z QX =9 B16.

## Solver and validation requirements

Track the whole three-column span. Find exact independent witness rows on
the GPU, retain rank and null directions, reconstruct a rational particular
solution and kernel basis, and check them on every row over the integers.
A failed individual basis term does not exclude its linear combinations.
Return an exact affine coefficient family or an exact inconsistent minor.

Use int8 tensor-core contraction for the BF/V product and full DP4A replay.
Evaluate quartic factors with exact integer GPU contractions, with guarded
packing and full-row coverage. A separate arithmetic replay must check the
same factors. Preserve zero/repeated-index and sign controls.

A passing coefficient family still requires the unrestricted off-shell
three-gravitino Noether identity, including a tested delta psi2 and any
remaining quartic channels. It does not prove irreducibility.
