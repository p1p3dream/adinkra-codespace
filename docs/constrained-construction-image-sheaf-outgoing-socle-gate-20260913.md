# Frozen finite outgoing socle gate, not yet launched

## Carrier and endpoint

Use ONLY M=im(F:U_O->U_O), F=Fhat120, for the FULL ordinary scalar over the
flat split-frame completion of R_(p²). The uniformizer is s=p². The saved
identity is F²=C s^8 F with nonzero constant C. The active Clifford algebra
is a split matrix algebra over O; all reductions below use its actual
integral Morita model, with the compensated Spin9 action.

The desired result is an embedded physical solution module in M/sM:
the unique even Spin9 scalar v in the reduced image fiber must be killed by
outgoing radical16 AND outgoing null-rotation9. It is not a direct quotient.
The direct-head obstruction is already closed. A scalar can lie in both the
radical image and the socle; no self-duality of this fiber is assumed.

Prerequisites already certified: the14 ambient scalar invariant tensors
and physical active/radical16 isometry. Their seal is
5b170281cdf30fd66e8de060d959756fe5a178025558e22b45e586238ffff93a.
The physical256/Fock256 join, scalar operator action and scalar image
content remain separate prerequisites. This note launches no computation.

## 1. Exact rank-one scalar image without Smith elimination

After the Clifford/frame/dual join, diagonalize the RADICAL PBW degree N
on the scalar14 space over the constant characteristic-zero field. Repeated
N eigenspaces cause no problem; retain their full bases. Prove from the
actual homogeneous operator that

    F(s)_(k,l) = s^[8+(l-k)/2] F(1)_(k,l).

The nonzero support must have k and l of the same parity; do not assume this
from the overall parity of a scalar tensor. Recover the rank-one factor

    F(1)=u v^T

with every exact scale retained. Let K=max{k:u_k!=0} and
L=min{l:v_l!=0}, including all coordinates in each degree eigenspace. Set

    a=8+(L-K)/2,
    w_k(s)=s^[(K-k)/2]u_k,
    h_l(s)=s^[(l-L)/2]v_l.

Then F(s)=s^a w(s)h(s). Both w and h have a unit coordinate, so the EXACT
scalar image lattice is O times m(s)=s^a w(s). Its saturation is O w(s), a
DIFFERENT lattice if a>0. Selecting any nonzero input coordinate of minimum
degree L, then dividing only by the constant h_l, gives an integral
preimage b with F b=m. No division by s is permitted here.

Check0<=a<=8 from the saved polynomial/Smith bound. The old pointwise-null
image has no Spin9 scalar, so a>=1 is an independent consistency check.
The vector m is nonzero in M/sM even though its ambient reduction mod s can
be zero. All future action tests act on this generator, not on w.

## 2. Only one chosen charge and one chosen rotation are necessary

For a nonzero radical charge r, define the actual deformed integral operator
R_r(s), with the unit-Chevalley expression for wedge+s contraction and all
preceding-factor parity signs. It commutes with F. Compute

    y_r=R_r m=F R_r b.

The condition is y_r in sM, NOT ambient divisibility by s. The associated
Spin9 map16->M/sM has two possible multiplicity channels. Nevertheless,
once the scalar and equivariance premises are certified, its kernel is a
Spin9-invariant subspace of irreducible16. Therefore an exact zero for ONE
fixed nonzero r proves the full radical map zero, provided the entire
output vector is tested. Testing one selected output coefficient zero does
not do this. A nonzero witness for either output channel rejects the socle.

This avoids resolving or normalizing the two target16 copies. It does not
allow dropping either copy or replacing a full-vector identity by a sample.
In the Q-PBW exterior model, R_r=epsilon_r+s iota_r. The saved D-left
quantization has Q_a X=-alpha(X)d_a, so its D-PBW symbols instead give
Q_a=-epsilon_a+s iota_a for the same D bilinear. The preceding active-factor
parity and actual radical metric must also be transported. For integral b, the
s iota term already maps to sM, so the outgoing class can be tested using
the correctly signed F epsilon_r b. This simplification is valid only after the actual graded
Morita action has been joined; it is not a unit-Clifford substitution.

## 3. Two certificate alternatives avoid full target lattices

Write t=R_r b, or the appropriate rotation preimage below.

### Zero certificate

Export an integral finite polynomial preimage c satisfying

    F(t-s c)=0 mod s^9.

Since the residual is in M and in s^9 U, the saved bound gives

    M intersect s^9 U=s^9 L_sat subset sM.

Thus F t is in sM. This requires nine jets, coefficients0 through8, computed
without division of truncated coordinates. It does not require a complete
ambient16 basis or the target image Smith basis. The preimage c must be
explicit and all-coordinate equality must be checked, either by independent
complete gathers or an exact factorized operator identity. Sparse sampling
cannot certify zero. The immediate case t in sU takes c=t/s.

### Nonzero certificate

Export an INTEGRAL dual ambient row ell with

    ell F-C s^8 ell=0 mod s^9,
    ell(t) !=0 mod s.

No self-adjointness premise is needed. For any integral z in ker F, the
first identity implies C s^8 ell(z) in s^9 O, hence ell(z) in sO. Therefore
F x -> ell(x) mod s is a well-defined functional on M/sM. Its nonzero value
on F t proves F t not in sM. An exact eigenrow is also sufficient, but is
not required: the displayed nine-jet congruence is enough. A rational row
with an s pole is NOT an acceptable substitute. The eigenrow congruence
must cover all input coordinates, not merely those used to find it.

This gives a compact certificate without the full target multiplicity
basis. Searching a chosen small preimage/dual-row ansatz can be inconclusive;
failure to find either certificate is not a zero or a negative theorem.

### Forbidden projector shortcut

F/(C s^8) recognizes the generic image and its saturation, not M. Applying
it to y/s and observing an eigenvector identity cannot decide y in sM.
For example, the image of diag(1,s) has saturation O²; its vector s e2 is
not in s times that image although (s e2)/s lies in the saturation.

## 4. Null rotations are a separate test

Use an integral stabilizer lift for p(s)=k+(s/2)n:

    J_i(s)=(k-(s/2)n) wedge e_i.

It preserves p(s), U_O and M. The limiting constant J_i(0) need not preserve
the deformed image lattice and must not replace this lift. Include the
correct frame transport and any connection terms dictated by that model.

J_i(s) acts on the active Clifford generators. To obtain an operator on the
Morita multiplicity, subtract its inner active-Clifford derivation. In a
frame where [J,q_b]=R_b is purely radical and {q_a,q_b}=2g_ab, the mixed
correction is

    T_J=-(1/2) sum_(a,b) g^ab q_a R_b,
    [T_J,q_c]=R_c.

Then J_tilde=J-T_J commutes with the active generators. Any active-active
piece needs its own usual quadratic Clifford correction. Verify these
commutators in the frozen convention instead of guessing a transpose.
Every term in T_J commutes with F, so J_tilde also preserves M.

After the radical zero certificate, T_J annihilates the candidate physical
module modulo sM. Hence raw J and corrected J agree on that candidate in
the special fiber, but this does NOT make the null-rotation action zero.
The reduced even image has one vector9 channel. As for16, ONE fixed nonzero
rotation direction suffices if its entire outgoing vector is certified zero
and Spin9 equivariance has been established. Apply the same preimage or
dual-row certificates with t=J_tilde b. Retain the full action if the active
correction cannot yet be constructed; do not report a Morita scalar result.

## 5. Acceptance and precise scope

Accept the generic-null embedded physical S only after:

1. The scalar14 operator and rank-one/content factorization are exact.
2. The chosen scalar generator is primitive in M, not merely in saturation.
3. The radical test has a complete zero certificate, covering both channels.
4. The corrected null-rotation test has a complete zero certificate.
5. All charge/frame/dual conventions and nine-jet precision are bound.

One valid nonzero outgoing certificate rejects this SOCLE candidate, not
all equation kernels, subquotients, other lattices, or other prepotentials.
Passing produces a generic-null solution submodule. It does not yet give a
polynomial global equation/gauge presentation, behavior at the origin,
off-shell auxiliary completion, or11D irreducibility.

The smallest next solve is scalar rank-one content, followed by a chosen
radical action with explicit preimage/dual certificates. A full scalar/16/9
Smith platform is neither authorized nor necessary to formulate this gate.
