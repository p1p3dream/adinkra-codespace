# Frozen scalar compression prerequisite for the image-sheaf SOCLE test

## Correct endpoint

The carrier is M_full=im(Fhat120:U->U), localized at(s=p²), followed only by
flat completion and a split active-Cl16 frame. The direct physical quotient
is analytically excluded: M/sM is a quotient of full regular U/sU, whose
radical head has no physicalS multiplicity. This gate is NOT that quotient
test. A later equation-kernel/SOCLE test asks whether the unique even scalar
of the reduced image fiber is killed by outgoing radical16 and null-rotation9
maps. No image-fiber self-duality is assumed. Even integral self-adjointness
only identifies M* with the saturated generic image L, not M itself.

This first executable prerequisite certifies the14-dimensional AMBIENT
scalar invariant tensor space. It does not yet compute the image lattice,
the two outgoing radical coefficients, or the null-rotation coefficient.

## Actual ambient representation and duals

In the null-frame PBW regular Q module, active Morita reduction gives

    W_ambient = S_a* tensor Lambda•R,

where R is the16-dimensional radical Spin(9) spinor and S_a is the physical
active Clifford module. A separate UNIT-metric Chevalley quantization gives

    Lambda•R = End(S_r) = S_r tensor S_r*,
    W_ambient = S_a* tensor S_r tensor S_r*.

This is a genuine graded Spin(9)-module isomorphism, not only a dimension
match. Use the invariant forms on44,84 and128 to identify dual factors, with
the resulting Koszul signs retained. No arbitrary raw transpose on the
nonorthonormal44 or128 coordinate representatives is allowed.

The unit-metric identification does not turn the actual radical action into
unit Clifford multiplication. In the deformed algebra Cl(R,s g_R), left
radical multiplication is epsilon_r+s iota_(g_R r) on Lambda•R. Right
multiplication has the corresponding degree/parity sign. The unit auxiliary
Clifford matrices merely encode this exterior module.

Before any matrix is used as an active/radical identification, pin a
Spin(9)-equivariant16-by16 isometry. The physical null gamma payload, its
radical inclusion n and selector, and the active physical charge matrices
are already saved. A candidate is the restriction of slash(p) from the
active complement to the radical, with its nonzero constant norm retained.
Require all36 Lie intertwining equations and the exact Gram/isometry factor;
do not silently assume this candidate equals the identity. The old canonical
v1+s w1 operator frame must later be joined to this physical frame explicitly.

The following is a distinct Q-PBW coordinate convention, NOT an instruction
to reuse the stored null120 matrix orientation. In regular Q coordinates x->x omega, covariant D acts in the graded opposite
algebra, since D anticommutes with Q and D omega=Q omega. Antisymmetrized
k-fold D action gives (-1)^(k parity(x)) times right multiplication by the
corresponding ordered Q symbol. In particular an EVEN D symbol acts on the
right. Freeze the actual Q/D signs and bilinears; physical active Q matrices
must not be substituted for D matrices without this opposite-algebra join.

## Fourteen ordered tensor formulas

Let each physicalS factor have h in Sym²_0 V9, A in Lambda³ V9 and a
gamma-traceless vector-spinor psi_a in V9 tensor Sigma16. Matrices gamma_a
are the pinned real symmetric Cl9 generators. Every repeated index below
is summed; gamma_abc is antisymmetrized with unit normalized weight.
The ordered factors are distinguished. The14 covariants are:

1. tr(h1 h2 h3).
2-4. h_i,ab A_j,acd A_k,bcd, once for each placement i of h.
5. epsilon_abcdefghi A1,abc A2,def A3,ghi.
6-8. h_i,ab psi_j,a^T psi_k,b, once for each placement of h.
9-14. For each placement i of A, the two forms

    A_i,abc psi_j,a^T gamma_b psi_k,c,
    A_i,abc psi_j,d^T gamma_abc psi_k,d.

In every formula the remaining factor labels j,k retain their original
order. Field-type support makes the five BBB placements and three BFF
placements orthogonal. Within each A-fermion-fermion placement the two
formulae require an exact2-by2 Gram rank test.

The complete scalar multiplicity is14. One derivation uses the actual
Spin(10) Fock inventory restricted to Spin(9): one scalar at each q=+/-1
through +/-6, and two at q=0. Equivalently the tensor count has five BBB
invariants and nine BFF invariants. The latter uses multiplicities1 and2
of44 and84 in128 tensor128. The numerical Gram still has to prove that the
chosen formulas realize this complete space rather than a deficient span.

## Invariant projected Gram, not coordinate Euclidean Gram

Use redundant orthogonal tensor spaces to avoid inverting the nonorthonormal
physical representative Gram matrices. On ordered9-by9 tensors use

    P_h,ab;cd = (delta_ac delta_bd+delta_ad delta_bc)/2
               -delta_ab delta_cd/9.

On9-by16 vector-spinors use

    P_psi,a alpha;b beta = delta_ab delta_alpha beta
                          -(gamma_a gamma_b)_alpha beta/9.

These are orthogonal Spin(9)-equivariant projectors of ranks44 and128.
Use integer18 P_h and9 P_psi to evaluate the six distinct formula patterns.
The three-form basis is the sorted orthonormal84 basis. Keep every projector
scale explicitly. The other ordered placements are obtained by parity-correct
factor permutations, not independent rescalings.

Export the exact Gram norms, the2-by2 mixed A-fermion Gram block, and an
exact rank14 certificate. If a Gram determinant exceeds signed i64, use a
two-limb integer determinant or an explicitly exported nonzero modular minor
of the EXACT integer Gram with the matching dimension upper bound; never
allow an overflowing determinant. Complete coefficient maxima and summation
bounds must be checked before accumulation. At most a few million projected
coefficients per representative formula are needed, not the full16m-by14
ambient matrix. No full image Smith matrix is part of this prerequisite.

Check invariant contractions by the full36 Spin(9) Lie generators, with
independent signs/gathers or a factorized tensor-invariance certificate tied
to the already verified metric, epsilon and gamma intertwiners. Include
nonzero controls and a changed gamma/projector/coefficient control that fails.
Every numerical step must pass normal, memcheck, synccheck and replay under
the shared GPU lock, with matching exact payloads.

## Subsequent lattice gate remains separately frozen

The identity Fhat²=C s^8 Fhat gives s^8 L subset M subset L. Therefore
M intersect s^9 U=s^9 L is contained in sM, and

    image(Fhat mod s^9) / s image(Fhat mod s^9) = M/sM.

Nine jets suffice when this module quotient is computed directly, without
unjustified division of truncated coordinates. In the pinned saved quantization, Q_a X=-alpha(X)d_a and D acts on the
LEFT. The Q-PBW opposite description above is related by reversal and its
Koszul sign. Bind this change before importing any operator. Restrict the actual
LEFT-D Fhat matrix to complete ambient scalar/16/9 multiplicity spaces.
Their full bases, unlike the final image multiplicities1,2,1, are not yet
exported. Do not call an image character a lattice basis.

For the eventual SOCLE test use the unique even scalar image vector v and
check rho_a v=0 (two outgoing16 channels). The null-rotation test must use
an integral stabilizer lift such as J_i(s)=(k-s n/2) wedge e_i, and account
for its mixed active-radical inner derivation under Morita reduction, or be
performed after radical compatibility. Applying the constant limiting
rotation to the deformed lattice may fail to preserve it.

No physical equation kernel, polynomial global comparison or irreducibility
is certified merely by completing this scalar compression prerequisite.

## Executable scope refinement

The scalar Gram gate uses the pinned physical gamma/representative payloads.
It checks the proposed16-dimensional slash(p) charge join and36 bivectors.
The canonical active Fock256 to physical44+84+128 join is NOT yet supplied.
Thus rank14 here certifies invariant tensors, not their coordinates in the
old Fhat producer. The later operator pivot circuit remains blocked on that
finite join. Complete coefficient arrays for six representative patterns are
exported;14 ordered tensors follow by the specified parity permutations.
The full36 generator action is checked independently by sparse coordinate
gathers on those arrays. Integer Gram is accumulated by block reductions.
The two-formula determinant is checked modulo1000000007 only after its exact
integer Gram is exported; it proves rank over characteristic zero, not a
modular substitute for covariance. Every coefficient is bounded by the
explicit contractions: hhh <=729*16^3, hAA <=36*16, AAA <=216,
hFF <=81*16*8^2, AFF1 <=6*8^2, AFF3 <=54*8^2.
These bounds keep coefficient storage and all norm sums safely within i64.

## Chevalley action convention proof

For the auxiliary unit Clifford algebra c(r)c(t)+c(t)c(r)=2g(r,t),
Chevalley sends r1 wedge...wedge rk to the antisymmetrized Clifford word.
On a homogeneous word X of parity k,

    epsilon_r X = (c(r)X+(-1)^k Xc(r))/2,
    iota_r X = (c(r)X-(-1)^k Xc(r))/2.

Hence the actual deformed left radical operator is

    epsilon_r+s iota_r
       = ((1+s)c(r)X+(1-s)(-1)^k Xc(r))/2.

This follows by moving c(r) through the k factors with the Clifford
anticommutator. It preserves the stated exterior symbol and gives radical
anticommutator2s g. The graded tensor product additionally contributes the
parity of preceding odd factors. These signs are part of any future operator
join. At s=0 the operator is wedge, NOT the unit Clifford action.

The numerical16-spinor prerequisite pins g through T=slash(p)|active with
T^T T=4I, so T/2 identifies the Euclidean active label metric with the
Euclidean radical-spinor metric used by the physical tensors. The old
canonical null120 split metric requires a subsequent charge-frame map.
