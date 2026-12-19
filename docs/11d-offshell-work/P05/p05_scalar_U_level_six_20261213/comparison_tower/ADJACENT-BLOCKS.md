# Every allowed nondiagonal gamma transfer occurs

In the notation of [PF-LOOP](PF-LOOP.md), use **undoubled**
coordinates here. Let lambda and lambda+e_i both occur in S tensor T.
Then the vector Clifford action on S has a nonzero block between
them, in both directions. Together with PF-LOOP this determines the
entire pattern of zero blocks, not each reduced coefficient.

## A singular vector on a prefix

Use positive vector basis v_j and spin creators a_j with
gamma(v_j)=kappa a_j for a common nonzero kappa. The off-diagonal
general linear generators act by E_kj v_l = delta_jl v_k and
on spin by a_k a_j^*, consistent with the Clifford commutator.
Choose a highest vector u_i for lambda. Recursively, for j<i set

    d_j = lambda_j - lambda_i + i - j - 1,
    u_j = -sum_{j<k<=i} E_kj u_k / d_j.

Dominance of the upper endpoint gives d_j>0. Then
E_(l,l+1) u_j = -delta_lj u_(j+1), with a zero right side at
j=i. Indeed commute the raise through the numerator. For l>j the
commutator at k=l+1 cancels the derivative of u_l, when l<i.
For l=j the Cartan contribution at k=j+1 plus the remaining sum
has coefficient lambda_j-lambda_(j+1)+1+d_(j+1) when j+1<i;
at j=i-1 it is just lambda_(i-1)-lambda_i. Both equal d_j.
For l<j everything vanishes. The short raiser commutes with these
lowerings, since their column j is strictly below 4. Thus the sum
of v_j tensor u_j, j<=i, is singular of weight lambda+e_i.

## Its Clifford image does not cancel

Project u_j to the highest T line, writing the spin coefficient z_j.
Then z_i is nonzero: otherwise, at the least occupied spectator
depth, all simple raises on T kill that component by the highest
vector equations, impossible below the highest line. Its spin weight
has occupation n_i=0 because the upper endpoint exists.

In the recursion E_kj lowers on T and cannot contribute to this
projection from T. In z_k, k>j, occupation j is still n_j of z_i.
The creator convention gives a_j a_j^* equal to the occupation
projector. Anticommuting a_j past a_k gives

    a_j z_j = (n_j/d_j) sum_{k>j} a_k z_k.

The projected Clifford image is therefore kappa a_i z_i times
the product of (1+n_j/d_j) for j<i. It is nonzero. Equivariance
and multiplicity one put it in exactly the desired channel.
Reverse by compact adjoints. The vector-to-block map is nonzero
and hence injective by irreducibility of the vector; a fixed axis
sees a nonzero block, not necessarily on every common Spin(8) type.

## A hit test without Casimir arithmetic

For a spin sign vector nu write p_nu(k) for the number of pluses
in its first k positions. Every pure T line on either side must use
a channel T+epsilon/2 satisfying, simultaneously for all k,

    p_epsilon(k) >= p_nu(k),

or satisfying all four inequalities with -nu in place of nu.
Indeed a highest T input times the spin weight nu can project
only to a highest weight dominating that sum. The simple-root
prefix inequalities are precisely those above. The sum of two
opposite spin weight vectors has nonzero square after normalization,
so the fixed-label return forbids missing both alternatives.
Different nu give separate requirements, not a single intersection.
This last observation is not needed for the numerical edge counts.
