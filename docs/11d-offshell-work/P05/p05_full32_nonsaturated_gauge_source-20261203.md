# Nonsaturated gauge adds special kernel classes, not ordinary source poles

On an unramified DVR, a torsion class of the field quotient by **actual** nonsaturated gauge has a regular lift with an identically zero kinetic row. It cannot give a simple pole seen by regular gauge-conserved sources, nor any nonzero first normal pairing. The finite source-cokernel length is the determinant order on the free quotient alone; it does not include the length of field torsion.

## Two opposite gauge lattices

Let \(R=\mathbb C[[\delta]]\), let \(F_\pm\) be the free raw field modules, and write \(A_\pm=\operatorname{im}G_\pm\) for the actual gauge, \(S_\pm=\operatorname{Sat}(A_\pm)\), \(H_\pm=F_\pm/A_\pm\), and \(\bar H_\pm=F_\pm/S_\pm\). Then \(T_\pm=S_\pm/A_\pm\) is the torsion submodule of \(H_\pm\). The quotient \(\bar H_\pm\) is free. A splitting \(H_\pm\simeq T_\pm\oplus\bar H_\pm\) exists over \(R\), but no equivariant splitting is assumed.

Write the regular opposite pairing as \(K:F_+\to F_-^\vee\). The gauge identities are \(K A_+=0\) and \(A_-^T K=0\), the latter from the opposite formal adjoint. For \(x\in S_+\), some \(\delta^a x\in A_+\), so \(\delta^a Kx=0\) in a free target and \(Kx=0\). The same reasoning holds on the left. Therefore
\[
 K=\pi_-^\vee\,\bar K\,\pi_+,\qquad \bar K:\bar H_+\longrightarrow\bar H_-^\vee .
\]
Gauge covariance makes \(A\) invariant. It also makes \(S\) invariant since charges are \(R\)-linear; alternatively torsion in \(H\) is characteristic. Strict closure modulo actual gauge therefore induces strict closure on \(\bar H\), even if a lift of a free field can acquire a torsion component under a charge.

## Conserved sources, residues and length

The integral conserved source module on either side is
\[
 J_\pm=\operatorname{Ann}_R A_\pm
       =\operatorname{Ann}_R S_\pm
       \simeq \bar H_\pm^\vee .
\]
Equality of the annihilators uses torsion-freeness of source values: \(\delta^a j(x)=0\) forces \(j(x)=0\). When \(\bar K\) is generically invertible the response between regular conserved sources is exactly \(j_+(\bar K^{-1}j_-)\). Nonuniqueness of a field solution in the saturated gauge directions does not change it. In independent free Smith frames let \(\bar K\) have factors \(\delta^{e_i}\) up to units. Then
\[
 J_-/K H_+\simeq\operatorname{coker}\bar K,\qquad
 \operatorname{length}_R(J_-/K H_+)
   =\sum_i e_i=\operatorname{ord}_\delta\det\bar K .
\]
The inverse on the full regular conserved source space has poles \(\delta^{-e_i}\) on the nonunit factors; for \(e_i=1\) the corresponding residue is nonzero on suitable regular sources. No gauge Smith length is added to the determinant order.

At the special point the annihilator of \(A_-(0)\) can be larger than the specialization of \(J_-\). Their quotient is canonically \((T_-/\delta T_-)^\vee\), by dualizing the split short exact sequence over the residue field. Those extra source directions exist only after setting \(\delta=0\); they do not lift to conserved sources over \(R\). Similarly the actual special Euler quotient fits in
\[
 0\longrightarrow T_+/\delta T_+
 \longrightarrow \ker K_{\rm special}\text{ modulo actual gauge}
 \longrightarrow \ker\bar K(0)\longrightarrow0 .
\]
This uses freeness of the saturated quotient, not an equivariant decomposition of the special kernel.

For the first normal pairing, choose a regular saturated lift on either torsion slot; its entire kinetic row vanishes. Any different regular lift changes the first derivative by a term killed by the opposite null kernel, or by a gauge term already annihilated. Thus the first normal pairing factors through the two free-null kernel spaces and has their usual simple-factor rank. Field torsion gives **extra Euler-null classes with zero residue**, not the equation-cokernel torsion of the ordinary wave.

In explicit local Smith gauges \(G_\pm\) have effective entries \(\delta^{a_i^\pm}\) into the saturated coordinates. Then \(\sum a_i^+\) is a field-torsion length. The opposite dual gauge cokernel at the end of the effective gauge-field-equation complex has length \(\sum a_i^-\); it is \(\operatorname{Ext}^1_R(T_-,R)\). Neither length is the conserved-source cokernel length \(\sum e_i\). These are three different places in the local complex.

## Control and limits

The checker uses moving gauge frames with one exponent 2 on the plus side, one exponent 3 on the minus side, one unit gauge pivot per side, and a free kinetic \(\operatorname{diag}(\delta,1)\). The actual special Euler quotient has one torsion class and one wave. Its crossing is \(\operatorname{diag}(0,1)\), and the regular conserved response is \(\operatorname{diag}(\delta^{-1},1)\). A constant raw representative of the torsion class has a nonzero derivative row into a unit coordinate; its true saturated lift has no row at all. The distinct field, source and opposite dual gauge lengths are \(2,1,3\). This is a local control for the module argument, not a Lorentz-covariant model or a proposed auxiliary sector.

Thus if the free quotient still satisfies the hypotheses of the [unramified determinant parity test](p05_full32_scalar_stable_lattice_parity-20261203.md), nonsaturation does not change its determinant comparison with the [ordinary 256 simple zeros](p05_full32_ordinary_unramified_smith-20261203.md). The argument does not cover a different generic carrier, a generically singular kinetic on the free quotient, nonregular kinetic, special-point-only or distributional source observables, a solution-only identification ignoring the response, or a different homological field/equation comparison. It is not a global impossibility theorem.

Replay:

    out=$(mktemp)
    python3 scripts/offshell11/p05_full32_nonsaturated_gauge_source.py > "$out"
    cmp "$out" docs/11d-offshell-work/P05/p05_full32_nonsaturated_gauge_source-20261203.json

Receipt SHA-256: 2a893a4d9b79e53ab452242d9da7582a8d885527311f29bf36f816f0d2f9c3a4.
