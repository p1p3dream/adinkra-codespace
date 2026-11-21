# Independent exact outgoing-socle projector proof

This is an analytic audit, with no new GPU calculation. It concerns the
FULL ordinary-scalar image lattice at the generic null divisor, not the
pointwise image and not the source-constrained image. The numerical input
is the sealed scalar generator. All target statements below are exact
representation and operator identities, not sampled target coefficients.

## 1. Bound operator conventions and scalar generator

Work over the characteristic-zero DVR O obtained by flat localization and
split-frame completion at s=p². Put

    F=Fhat/115075344384000,        F²=s^8 F.

This constant rescaling does not change M=im F. In the fixed active-Cl16
Morita model, N is radical PBW degree and P_N=(-1)^N. The joined operators
obey, with B=N-8, C=[q,B], E=q-C and L=q+C,

    [B,E]=E,   [B,L]=-L,   [E,L]=2B,
    K=q²+B²-C².

Thus K has eigenvalue j(j+1) on an auxiliary spin j, and q is conjugate to
B, both with integer weights. These are identities of the pinned Clifford
operators, proved in the scalar14 sl2 compression audit before restriction
to scalars. They are not a normalization inferred from spectral agreement.

The actual primitive sign selects the P_N-odd scalar line. The scalar image
generator receipt has seal
71db30337cadbae2b8eabab378de025dce2308b84f70cbd1dcbb67f8de22e658.
It gives u[12,13]=(12,1), F(1)u=u, and the actual primitive image generator

    m(s)=s³u_13+s⁴u_11+s⁵u_9+s⁶u_7+s⁷u_5+s⁸u_3.

Here u_k is the full N=k projection. Its constant preimage under F has
entries [6,7,10,11,12,13]=(288,-144,-48,8,48,-8). In particular m is not
divided by its ambient content s³. Its class in M/sM is nonzero.

With the formal bookkeeping extension t²=s and T=t^N, the polynomial
scaling identity is

    F(s)=t^16 T^-1 F(1) T,        m(s)=t^19 T^-1 u.

The resulting identities below have only nonnegative even powers of t,
so descend to O. No ramified-lattice substitution is used.

## 2. Complete small target envelopes

For the ambient reduced module S_D tensor S_r tensor S_r*, the q weight
range is -8 through8. The extreme first-two-factor representations at
q=8,7,6 restrict to Spin9 as respectively

    1,        16,        36 direct_sum 84.

The third physical factor is (44 direct_sum84 | 128), with its declared
dual and ordinary invariant form. The relevant multiplicities are:

                    q=8    q=7    q=6
    target16         0      1      2
    target9          0      1      1

For16, the q7 occurrence is in16 tensor84; the q6 occurrences are in
36 tensor128 and84 tensor128, each once. Useful decompositions are
16 tensor44=128+576, 16 tensor36=16+128+432, and
16 tensor84=16+128+432+768.

For9, the q7 occurrence follows from9 tensor16=16+128. At q6 the unique
occurrence is the contraction36 tensor84 to9. The alternatives36 tensor44
and84 tensor84 have odd total tensor index counts below9 after adjoining
the target9, so admit no invariant. For84 tensor44 to9, contraction would
put two antisymmetric3-form indices into the symmetric2-tensor and vanishes.
The 36 tensor84 contraction is unique.

Semisimplicity of the auxiliary sl2 and differences of successive q-weight
multiplicities therefore give the complete envelopes reaching |q|=6:

    target16: one spin7 plus one spin6, dimension28;
    target9:  one spin7, dimension15.

All lower auxiliary spins have |q|<=5. The saved formula for F(1) has a
right projector onto |q|=6, and A anticommutes q. Consequently F(1) kills
those lower spins and maps into these envelopes. N preserves the auxiliary
Casimir, so the same constant envelopes contain the full polynomial image.
No identity [A,K]=0 is needed or claimed. A may mix spin7 and spin6.

## 3. Exact N=2 to even |q|=6 projection

Let P be the projector onto q²=36 and P_N=+1, and D the projector onto
N=2. On either spin7 or spin6, each of their images is one-dimensional.
The overlaps are nonzero and their exact double-projection constants are

    D P D = alpha_j D,
    alpha_7=9/512,       alpha_6=1/2048.

One may compute these using the usual compact normalization of Sym^(2j)
of the two-dimensional sl2 representation. This is an auxiliary invariant
Hermitian form for proving a representation identity, not an assertion
that the saved physical ordinary Gram is a Clifford adjoint.

For j=6, the N2 vector is the extreme weight -6. Its overlap with either
q=+6 or q=-6 is 2^-6 in absolute value, hence alpha_6=2*(2^-6)².
For j=7, N2 has weight -6 and is x*y^13 in Sym14. The relevant rotated
coefficient is that of x^13*y in (x+y)(x-y)^13, namely1-13=-12. The two
monomial binomial norms agree, so each normalized overlap has absolute
value12/128=3/32. Hence alpha_7=2*(3/32)². The factor2 includes both q
signs; projection to even P_N does not introduce another factor because
the input D vector is already even.

These are basis-independent rational operator identities. On the target16
high envelope define Pi7=(K-42)/14 and Pi6=(56-K)/14. For any z in im P,

    b2=D[(512/9)Pi7+2048Pi6]z       [target16]
    b2=(512/9)D z                  [target9]

satisfies P b2=z and N b2=2b2. To see the inverse, P D P=alpha_j P on
each one-dimensional line. The projectors commute with K, so the two
summands do not cross. The formulas do not diagonalize A.

These expressions are constant rational preimages in the original ambient
module. If a globally defined D is desired, take the polynomial spectral
projector product over degrees0 through16 other than2. No target basis
expansion or Smith reduction is required.

## 4. General weight-one image-membership lemma

Suppose an operator R(s) on the reduced module:

1. commutes with F(s);
2. has R(s)=t T^-1 R(1) T;
3. reverses P_N;
4. carries the scalar to target16 or target9.

Set z=R(1)u. Commutation gives F(1)z=z. Since F(1) is supported on |q|=6,
z belongs to the appropriate high envelope, and it is P_N-even. Apply the
explicit b2 formula of section3. As F(1)=F(1)P on this even space,

    F(1)b2=F(1)z=z.

Now N b2=2b2 and homogeneity give the exact identities

    F(s)b2=t^18 T^-1 z,
    R(s)m(s)=t^20 T^-1 z=s F(s)b2.

Thus Rm lies in sM, not merely in s times the ambient free module. This is
an exact integral preimage certificate. On these even target subspaces N
ranges from2 to14, so all displayed exponents are nonnegative and even.
The zero case z=0 is included with b2=0. No target A coefficient, numerical
zero test, or nine-jet approximation is used.

## 5. Actual radical charges satisfy the lemma

In the bound D-left quantization Q_a X=-alpha(X)d_a, a radical Q acts as
-epsilon+s*iota, together with the fixed preceding active parity. Active
parity has N-weight0. Creation increases N by1; contraction decreases it
by1. Hence this actual sign convention has exactly weight1 as in the lemma.
It reverses P_N and commutes with the even left-D operator F. Its Spin9
parameter is16. Section4 proves all outgoing radical charges kill [m].
The proof is independent of an overall nonzero charge-frame constant but
the preimage formula uses the actual R(1), retaining that constant.

## 6. Actual corrected null rotations also satisfy the lemma

Use the fixed-frame integral stabilizer generator

    J_i(s)=(k-(s/2)n) wedge e_i,     p(s)=k+(s/2)n.

Use the covariant D-label Lie action, not the untransposed spinor-gamma
matrix. For its Clifford form diag(s*h_r,h_t), the identity
L*B+B*L^T=0 pins the off-diagonal blocks: delta D_t is proportional to D_r,
while delta D_r is proportional to s*D_t. Thus active maps to radical with
constant coefficient, radical maps to active with an s coefficient. There is no active-active block. On PBW symbols this induces
only N shifts +1 or -1 with the latter multiplied by s. Thus J has weight1
and reverses P_N. Covariance and Jp=0 imply [J,F]=0.

To act on the active-Clifford Morita multiplicity, subtract

    T_J=-(1/2)g^ab Q_a R_b,        [J,Q_b]=R_b,

where {Q_a,Q_b}=2g_ab on the active block. The Clifford identity
[Q_a R_b,Q_c]=-2g_ac R_b gives [T_J,Q_c]=R_c. Therefore Jtilde=J-T_J
commutes with every active Q. Active Q has N-weight0 and radical R weight1,
so T_J and Jtilde have weight1 and reverse P_N. Both commute with F.
A constant idempotent of the fixed active Clifford algebra defines Morita
reduction without a moving-frame connection term. These claims do not use
a momentum-dependent choice of vacuum.

Jtilde has a Spin9 vector9 parameter. Sections3 and4 give

    Jtilde_i m=s F(s)[(512/9)D Jtilde_i(1)u].

After radical vanishing, T_J kills the full active-Clifford module generated
by [m]. Consequently raw J and corrected J agree there, and the ordinary
null rotations also act trivially. Their vanishing is proved separately,
not inferred merely from radical invariance.

## 7. Precisely what follows

The nonzero even scalar class and its active Clifford orbit give an embedded
physical (44+84 | 128) solution module in the generic-null image-sheaf fiber
M/sM. The radical and null-rotation actions on it vanish by explicit exact
image-preimage identities. This is a socle submodule, not a direct quotient;
it does not conflict with the previously proved head obstruction.

The result is over the split generic-null DVR fiber. It does not yet give a
global polynomial equation/gauge presentation, extension through the origin,
real descent data, nonlinear dynamics, a source-constrained image statement,
or off-shell11D irreducibility. The sealed scalar-generator report correctly
retains its narrower unverified-socle flag: the outgoing theorem is this
separate analytic result, not a silent change to that receipt.

## 8. Local receipt and convention dependencies

The following are direct local citations, not external representation data.
SHA256 values were reread from the local receipt files for this audit.

- [Complete Fock charge inventory](../results/fock_little_group_scalar_spectrum_v2/validation_report.json),
  c5a5fa7f05e49d62ccb9df0889e710f08ae819083d1da6de84f2343bfadd7aec.
  Its actual charge sectors have dimensions1,16,120 at each sign of8,7,6,
  with doubled D5 highest weights respectively00000,1111(+/-1),22200.
  These precise extreme channels are the only inventory inputs to section2.
  The Spin9 tensor decompositions and sl2 weight differences in section2
  supply the target-envelope argument, not a claim that a target28/15
  numerical basis was exported.
- [Scalar invariant basis](../results/image_sheaf_scalar14_basis_v1/sealed_report.json),
  5b170281cdf30fd66e8de060d959756fe5a178025558e22b45e586238ffff93a.
- [Even physical/Fock join](../results/constrained_construction_fock256_join_v1/sealed_report.json),
  755fb426995529bc33fb01eb413f52a7660929f7b8c25968467078ccdc0e9014.
- [Exact q/N compression](../results/constrained_construction_scalar14_qn_v1/sealed_report.json),
  3a3d8ee5ae35c490467bfde89a95313837216a393728ad9997799bfdf8394818.
- [Actual primitive sign](../results/constrained_construction_scalar14_primitive_sign_v1/sealed_report.json),
  3e74ea820ba14762ed7ff5b4f92a155a393a4b1859bbfeab79c66474fd378218.
- [Primitive scalar image generator](../results/constrained_construction_scalar14_image_generator_v1/sealed_report.json),
  71db30337cadbae2b8eabab378de025dce2308b84f70cbd1dcbb67f8de22e658.
- [Pinned three-factor operator coordinate contract](constrained-construction-scalar14-operator-coordinate-contract-20260913.md)
  and [full Clifford sl2 calculation](constrained-construction-scalar14-sl2-compression-audit-20260913.md)
  fix all operator signs, degree normalization and opposite-factor variance.
- [Independent covariant-label rotation audit](constrained-construction-scalar-image-outgoing-weight-audit-20260913.md)
  supplies the fixed-frame off-diagonal and mixed-inner-correction check.
- [Image-sheaf/DVR audit](constrained-construction-rank120-image-sheaf-audit-20260913.md)
  supplies flat localization, the actual Morita character and the distinction
  between the image fiber and its pointwise-image quotient.
