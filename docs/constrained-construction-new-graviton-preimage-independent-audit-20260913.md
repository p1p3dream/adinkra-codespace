# Independent audit of the bounded new-graviton preimage recipe

This audits the factorized convention before the8960-coefficient producer.
No numerical witness or new physical field map is claimed by this note.
The source is the NEW degree3 preimage, not the excluded old theta16 lift.

## 1. Right-Q pairing and inverse Morita sign

For the bound8-mode Fock matrices g_a and parity Pi, the proposed pairing is

    C_F[u,v]=(-1)^popcount(u & 0xAA) delta_(v,u xor255).

Its complementary signs give C_F²=I and [C_F,Pi]=0. Its required generator
identity is g_a^T C_F=C_F g_a. Therefore for A_a=Pi g_a,

    -A_a^T C_F=C_F A_a.

Together with the already sealed J generator join this gives the physical
right-Q covector y=C_F J^-1 h. No physical Gram is being used as a Q-adjoint.
The producer must verify all16 displayed generator identities, not infer
them solely from the existence of a Spin9-invariant pairing.

The full graded inverse Morita map, with physical S_Q first, is

    h tensor a tensor r  ->  (-1)^(|a||h|) a y^T tensor r.

Here |a| is the active-D Fock parity of the multiplicity column. To derive
it, the saved active right action on an active matrix x is

    Q_a(x)=-Pi x(Pi g_a)=-Pi x A_a.

The graded signs from moving an active generator past the radical factor
cancel those from its contribution to total parity. Substituting x=a y^T
and using -A_a^T C_F=C_F A_a supplies the factor(-1)^|a| when h changes
parity. The displayed inverse-Morita sign compensates it exactly.

For the requested bosonic h, |h|=0, so the map is simply a y^T as proposed.
In this preimage |a|=1, so its later fermionic partner requires an extra
minus. A bosonic witness must not silently certify that odd-field map.

## 2. Covariant tensor conversion

Use the actual scalar preimage coefficients
[6,7,10,11,12,13]=(288,-144,-48,8,48,-8), the saved BFF signs, and
U=J^-1 G^-1. The correct multiplicity tensor is

    B(i,j,k)=U(i,a) U(j,b) C_b(a,b,c) J(c,k).

The first two covariant indices are raised with G^-1 before conversion;
the third uses J, not J^-1 or J^-T in this coefficient orientation. This is
the previously sealed mixed-variance convention. Each B_i is a radical
Clifford matrix. The exact N3 certificate proves its inverse Weyl expansion
has ONLY degree3 radical words, including after selecting the physical h.

## 3. Both normalized trace factors are necessary

For the active Clifford form h_ab=-c_a delta_(a+b,15),

    g^a=-c_a g_(15-a),
    active coefficient=(1/256)trace(g^a beta_R y^T).

This trace is equivalently (1/256)y^T g^a beta_R. It gives the first leg
of the proposed contraction y^T g^a U.

The radical form is the opposite, +c_a delta_(a+b,15). For degree3, the
trace-dual Clifford reversal contributes(-1)^3=-1. Raising the three
indices produces their complementary indices in REVERSE sorted order,
which contributes another(-1)^3=-1. The two signs cancel, giving

    beta_R=(product_(r in R)c_r)/256 * trace(W'_barR B).

Thus the radical1/256 and active1/256 factors are independent. Neither is
removed by the matrix dimension of an intermediate contraction. Also

    W'_R=-Pi W_R(g)

for three radical generators g'_a=Pi g_a; the minus comes from moving the
three Pi factors through the odd g factors. Weyl antisymmetrization retains
this identity, including words with Clifford contraction terms.

## 4. Abstract versus canonical order and literal theta coefficient

The inverse Morita expansion uses abstract active-first tensor radical
order. Its degree1 active term is t_a r_R. The literal source uses canonical
sorted32-generator order, with all radical indices0..15 before all active
indices16..31. Moving one active generator past three radical generators
contributes a MINUS sign.

For the sorted combined mask I=R union{16+a}, the cyclic derivative-top map
has coefficient(-1)^sum(I). This convention applies the sorted derivative
product rightmost first. The parity twist in Phi=H alpha contributes no
additional sign because the total degree is4. Thus the literal theta28
coefficient is the doubly trace-normalized active-first coefficient times

    -(-1)^sum(I).

Its theta mask is the complement of I in32 bits. The radical-dual theta
half contains13 variables. The complete factored preimage can also have
active odd degrees3 through15, hence theta levels26 through14; testing the
8960 level28 coefficients neither expands nor excludes those other levels.

## 5. Required producer controls and scope

Before acceptance retain:

- all16 C_F dual-generator identities, inverse and parity checks;
- exact h transport and its even parity;
- the signed active and radical metrics and both1/256 trace factors;
- independent sequential/packed radical Weyl gathers;
- the canonical order and derivative-top sign at the exported witness;
- actual invariant-tensor embeddings and first-two index raising;
- pre-product accumulator bounds, denominators and content reductions;
- immutable input/output separation, four modes and byte-identical replay.

A nonzero level28 coordinate certifies that component of the specified new
bosonic preimage. By the already proved exact inverse Morita map and
Ftilde b=m, its image is the corresponding physical h tensor m. This is not
a complete44/84/128 source map, a metric gauge identity, membership in old
C_sigma, a global polynomial normalization, or an engineering grading join.
The coefficient is an integral local-frame source witness, not permission
to divide the output generator by its s³ content.

## 6. Preflight producer source review

The new producer is
[cuda/constrained_construction_new_graviton_theta28_v1.cu](../cuda/constrained_construction_new_graviton_theta28_v1.cu).
Its SC14QN01 and FK256J01 offsets match the saved ABI. The six q/N typed
arrays already contain the BFF minus signs; applying them again would be
wrong, and this producer does not do so. Only first-leg128 is retained,
which is exact for all six nonzero b coefficients.

The implementation forms y[u]=C_F[u,u xor255]*InvNum[u xor255,0]/192,
then y^T g^a U. It contracts the covariant b tensor, forms U C J, and uses
Y[input,output] for trace(W'_barR Y). These orientations are correct.
It retains both trace denominators and the literal mask sign from section4.
The independent direct radial action is compared for every one of the
8960*256 word/state gathers. All16 C_F identities and576 diagonal active/
radical trace normalizations are checked separately.

Pre-product bounds correctly include two products per Gaussian component,
256-term matrix sums, the active word factor2, and the degree3 radical word
bound8. The unreduced denominator ceiling is3456²*192*65536, already below
signed64. The covariant integer b sum is bounded by544*216. Subsequent
shared-content reductions keep all charge and coordinate scales together.
Inputs and outputs are separated by canonical-path alias checks.

No blocking implementation defect was found in this preflight review.
A zero witness should be reported separately from implementation validity;
it would only close this level28 witness gate negatively. The final runner
must bind the image-generator seal because its b coefficients are literal
constants in the producer rather than read from the generator payload.
Four-mode outcomes and the final source hash remain the owner's receipt.
