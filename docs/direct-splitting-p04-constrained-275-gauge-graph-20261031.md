# P04 constrained 275 gauge graph: exact progress and remaining closure tests

**Scope.** This note concerns the original ten-copy, 2,387-dimensional bosonic auxiliary module in the fixed P04 old-law construction. It does not establish an off-shell multiplet or irreducibility. The calculations use the archived physical component maps and the same projected hook429 conventions as the prior P04 receipts.

## 1. Why an isolated hook gauge extension fails

At (p=e_0), the projection of the old auxiliary gauge image into the hook429 has rank 55. The hook decomposes under the nonnull stabilizer as (10+45+54+320). An added transverse symmetric tracefree (54) raises that rank to 109; an added spatial-hook (320) raises it to 375. A natural Lorentz-covariant degree-one map from a symmetric tracefree (65) gauge parameter is

\[
G_H(p,h)=P_{429}(h_{i[a}p_{b]}).
\]

It has rank 64 at (e_0), with the vector (10) already in the old gauge image. The complete 605 pure-hook source-coordinate, charge-pair ((0,0)) response drops from rank five to rank four modulo the new (54). Its exact one-dimensional relation has coefficients

\[
(-8/1377,-11/510,2/17,123/1360,1)
\]

on ((R_{\rm old},U,M,V,-1)), checked against all 8,082 nonzero quotient rows. **The rank drop does not solve the frozen A-to-A equation.** Both the frozen-old and negative-identity coefficients must equal one, but the unique relation has endpoint ratio ((-8/1377):1). No scaling gives ((1,1)). The separate 320 extension gives rank three with two relations and passes this fixed-endpoint test, but it is a much larger gauge change. Neither calculation is full closure.

The isolated 54 extension is incompatible with the frozen (Q) action. On all 54 gauge directions and 32 charges, the frozen auxiliary-to-old-gravitino map has exact rank 288 modulo the unchanged old gravitino gauge. Those 288 directions are the spatial gamma-traceless vector-spinors. A direct return witness is

\[
(Q_0Q_0G_H(h_{12}))_{h_{2,10}}=5040/160=63/2,
\]

where (h_{2,10}) is outside the old metric gauge image at (p=e_0). The exact 39-row old-old/gauge affine system in the original seven active auxiliary irreps forces the relevant hook return combination (c_1+c_2-c_3=21/40). A 23-term dual separator proves that value on all 82 product/gauge columns. Hence varying the old (Y) coefficients within this support cannot set the displayed metric cell to zero. A correlated degree-zero hook65 component also cannot help: each of its 24 return words has zero response in that cell. At degree one, (V\otimes65=11+429+275); the form11 contraction vanishes on transverse (h_{12}), and 275 is absent from the original auxiliary module.

Primary receipts: `hook_gauge_extension_rank.json` (SHA-256 `4b199f05b545ead370b836a3c71d6dab3486bf2a9d7f1221849c32ec47025e72`), `hook_gauge_extension_span.json` (`368bfeb8eb563d8f142d70bb6c4db10e991a8b01a675f6d03298d176adcc5936`), `hook_stf54_q_gauge_rank.json` (`6aa3c2a21761b2da07cd93affa68c8096080b9abc7d64822dd02b8444de3ef9f`), `hook_stf54_old_y_affine_separator.json` (`1e9b4cb4584fe1e7740c89be7898b91b0f5a580170b4dde620e03d138d92fa18`), and `hook_stf54_correlated_gauge_screen.json` (`f1d4ed13eb6e1118f6c042ee7fe821af168863e8016302dd77890f39fb13b913`). Independent replays: fixed-endpoint mismatch `hook_stf54_span_endpoint_independent_audit.json` (`7917b518311ce88eb7c85c111599c542ea98d8fe43c9f33e8db90cc827390ba0`), affine separator `hook_stf54_old_y_affine_independent_audit.json` (`fa6ea8b8fdaedeb507d2b62ce3886da7a69db27103c0ea91659c58ea17f403b4`), and correlated screen `hook_stf54_correlated_gauge_independent_audit.json` (`fd073d749b4254147e8821854323803d67be7b737d5d8e944c2add89430f2006`).

## 2. A category-changing 275 compensator removes the one-step obstruction

Let (R=\mathbb Q[p_0,\ldots,p_{10}]), and use the constrained polynomial gauge-parameter module

\[
P=\ker\{C(p):\operatorname{Sym}^2_0 V\otimes R\longrightarrow V\otimes R\},
\qquad C(p)h=p^a h_{ab}.
\]

This is not a projector using (1/p^2), and its elements are not 54 unrestricted constant parameters. The fiber has dimension 54 at a nonnull (e_0) and a nonzero null (e_0+e_1). Exact computation over (R) gives 1,144 homogeneous quadratic generators and 5,005 linear first relations:

\[
R(-3)^{5005}\longrightarrow R(-2)^{1144}\longrightarrow P\longrightarrow0.
\]

The 1,144 generators have the Weyl double-curl interpretation (h_{ab}=p^cp^dW_{acbd}). The exact syzygy computation also finds 11,583 next relations. At the null reference point, an 11-by-11 constraint pivot minor has determinant (-1), and the global quadratic generator matrix evaluates to rank 54.

Add a symmetric tracefree rank-three boson (T\in275), with constrained graph component

\[
G_T(p,h)=\operatorname{STF}(p_{(a}h_{bc)}).
\]

For (h\in P), the displayed tensor is already tracefree. Its 275 component has rank 54 at the null reference point, verified at two primes. This rank is a unit minor over the local null DVR: the new graph image is primitive there and does not vanish merely because (p^2=0). This says nothing about saturation of the preexisting auxiliary gauge image elsewhere.

The natural return (Y_T(T)_u=T_{uab}p^a\Gamma^b\epsilon), with the physical metric bridges on both (h) indices, satisfies on (P)

\[
Y_H G_H+5040Y_TG_T=0
\]

coefficientwise in the full 352-dimensional old fermion space. The e0 test covers every one of the 54 transverse tracefree basis directions, all 32 charges, and all 352 old-fermion coordinates, totaling 608,256 exact zero cells. The archived old boson return independently gives 9,676,800 zero physical-boson quotient cells. The typed curve test includes timelike, spacelike, mixed boost, and nonzero null momenta, including constrained parameters with longitudinal entries. It checks 78,848 further old-fermion cells and detects both omitted metric bridges. Equivariance of the natural tensor maps, the already audited Lorentz covariance of frozen (Y_H), and density of nonnull points in the rank-54 parameter bundle over (p\ne0) extend the e0 identity polynomially to the null cone. On (P), (Y_TG_T=p^2 h^{ub}\Gamma_b\epsilon), so both separate old-fermion descendants vanish at null, while the gauge graph itself remains primitive.

Primary receipts: `hook_stf54_275_compensator.json` (`6e9b86ebacdb15dd71504be0cbe9493102e1875d6b7836d0d6b4cafa92c9f495`), `hook_stf54_275_curve_covariance.json` (`70a9ed305309c28f0a71d4c0efcda66eb628fe363bc829c40a095d1f729b00ec`), `hook_stf54_global_syz.json` (`83f22484491728e3783b3a8ccb6551fb6021ad0687f0ee39deb80ec2dc571460`), and `hook_stf54_275_dvr_rank.json` (`817a6dc9c7f9deab883db6b3980d670fe121b6e1bb1d336f9d44b4037743ea49`). Independent audits: `hook_stf54_275_curve_independent_audit.json` (`3db1155c81481d59ac6ec2dc1b175edbe8c1e9739fc2b576d1cd10e80d08675d`) and `hook_stf54_syzygy_independent_audit.json` (`8c8c5f98ac2643b59ea0c34434c86b6aa149824eda55bc379d1401615fe8f203`).

## 3. What the compensator does not solve

The new gauge graph has vanishing **old** fermion return. That is only a one-step gauge-cycle result. A nonzero gauge graph cannot be annihilated by every full supercharge at generic nonnull momentum while satisfying (\{Q_\alpha,Q_\beta\}=2(C\Gamma\cdot p)_{\alpha\beta}) on raw fields. New fermionic descendants or a changed gauge/closure category are required.

The 275 does not occur in the complete degree-zero old-fermion-to-auxiliary (X_0) inventory. The exact character identity is

\[
S_{32}\otimes275=W_{1760}[2,0,0,0,1]\oplus W_{7040}[3,0,0,0,1].
\]

Among (W_{32},W_{320},W_{1408},W_{1760},W_{7040}), only the last two have a constant (S\otimes W\to275) channel, one each. The smallest representation-distinct reciprocal fermion is therefore (W_{1760}). It also has one constant channel to the hook429 and three momentum-linear hook-source channels, but channel counts do not establish simultaneous gauge descent or closure. Two natural (275\to W_{1760}) momentum-linear maps were constructed with the gamma-traceless symmetric-tensor-spinor projector. One vanishes on a selected null gauge direction, while a Clifford channel survives. Earlier pointwise null quotient counts reduced against the wrong e0 gauge basis and are superseded.

At generic nonnull momentum, the original ten-copy auxiliary space has dimension 2,387 and minimal gauge rank 352. Adding the 275 and the independent constrained rank-54 graph gives dimension 2,662, gauge rank 406, and quotient dimension 2,256. The old-fermion quotient can factor through at most 320 dimensions, leaving an (A\to A) rank gap of at least 1,936. Including the 175 old physical bosons gives 2,431 bosonic quotient classes versus 320 old fermionic classes, a parity gap of 2,111. A single 1,760-dimensional fermion cannot fill either bound. (W_{1760}\oplus W_{320}) clears the (A\to A) rank count by 144 but remains 31 short of the total parity count; this is only a dimension screen, not an admissible module.

Character/size receipt: `compensator275_fermion_inventory.json` (`f5eee7b11c24b1c82909f14098566bd83832ea9e7161286c25858aafc0ae29ae`). The natural-operator canary `w1760_275_low_slice.json` (`0d8b8844bc0740843fa0bf33a5e2674a60b94044d37b2d7c11e56a63afff4f9a`) has an independent typed audit `w1760_275_low_slice_independent_audit.json` (`1070a111d18b51aad63f949f56bce9d12cd6591e3dc68058071f7c85a345fa4a`).

At nonnull e0, the two (275\to W_{1760}) channels followed by the unique constant hook return have gauge-quotient rows

\[
\begin{pmatrix}-800/3&-560/3\\-90&-180\end{pmatrix},\qquad\det=31200.
\]

One W1760 copy with nonzero hook return therefore cannot also have a nonzero source from the new 275 gauge graph under these frozen maps. The actual-null hook gauge basis was rebuilt at (p=e0+e1): the tested return is gauge-valued on all 1,024 charge pairs for either old gauge momentum-sign convention. The nonnull minor, not the null sample, supplies the one-copy obstruction. The receipt is `w1760_275_gauge_minor.json` (`dcd3a4320fb4ddc76dddbb40dbb3cad16ccc08b7a6103c243a4e65a5d2055009`); independent audit `w1760_275_gauge_minor_independent_audit.json` (`03827fd0165ed6c23f3c695624c7f9db5d6e7799f8467ebf4f20c892797842fd`).

Adding one W320 source channel gives a compact gauge-kernel vector (1,-1,-3) on the two W1760 channels and W320. Its hook return is gauge-valued on 2,048 tested charge pairs across offdiagonal and diagonal STF54 controls at e0. The receipt is `w1760_w320_275_gauge_kernel.json` (`a2dc93805d114422cf9607e44f2caf89f0e4230097403dd546b4a891d1b7cf51`); independent replay `w1760_w320_275_gauge_kernel_independent_audit.json` (`f6a8f1a0590c6757824f2683da828dc7b903b1ba9cb922565b42a1e2f445b4e6`). The W320 source equals the old-fermion 275 return (Y_T), and its hook return obeys the previously audited duplicate identity (X_H P_{320}=X_H). Thus this kernel accommodates a gauge graph but does not produce a new hook operator class.

**Stop rule.** The 275 graph repairs one-step gauge descent but fails the frozen pure-hook A-to-A equation because the fixed old/identity endpoint ratio remains incompatible. The displayed (275\to W\to429) paths vanish on pure-hook source input, so their gauge kernel does not change that result. Reopening this architecture requires genuinely new (429\to W) source operators or changed frozen old laws, while also filling the 1,936 A-to-A rank gap and 2,111 parity gap. The compact W1760+W320 gauge kernel is retained as a control, not promoted to an off-shell construction. No result here establishes a physical scalar-superfield quotient or 11D irreducibility.
