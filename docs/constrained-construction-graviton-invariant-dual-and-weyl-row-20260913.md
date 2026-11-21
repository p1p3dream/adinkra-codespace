# Primitive graviton dual and the gauge-aware Weyl observation

September 13, 2026. Normalization and map specification, not a quotient theorem.

## One graviton copy, with a fixed normalized dual

The bound scalar inventory has multiplicity **one** for20000 at theta16.
There is no second65 copy to select or mix. The certified embedding
`iota:Sym²_0 V -> exterior16 S` is fixed by `iota(v1²)=h0`; its entire
image is primitive. This is the same embedding used in both polynomial
constraint-kernel lifts U_pm, not a newly fitted component embedding.

Let H_V be the contravariant form with squared norms1 on each v_i,v_-i
and2 on z. Let H_H be its induced form on Sym²_0 V. Source simple-root
raising/lowering matrices satisfy E_i=F_i^T in the sorted monomial basis;
the target matrices are adjoints for H_H. Transposing the intertwining
relations proves that `H_H^-1 iota^T` is itself a Lorentz intertwiner.
Schur's lemma then gives

`iota^T iota=N H_H`,
`pi_h=(1/N) H_H^-1 iota^T`,
`pi_h iota=I`.

This constructs the normalized invariant projection, despite using a
contravariant form to compute its coordinates. It is not an arbitrary
Euclidean projection onto a selected highest-weight slice. Equivalently,
normalize the adjoint for the invariant bilinear forms; uniqueness of the
single self-dual65 summand gives the same map.

The exact normalization is

`N=1432569600`.

A tiny device gate checked the three saved source vectors by two independent
norm reductions, including exact replay of the old h0 norm histogram:

| Tensor | Target contravariant norm | Source coefficient norm |
|---|---:|---:|
| T0=v1² | 1 | 1432569600 |
| T5=2v1 z | 4 | 5730278400 |
| T10=2z²-4v5 v_-5 | 24 | 34381670400 |

Normal, memcheck, synccheck and replay pass with identical outputs. All23
input/artifact bindings were verified locally. Seal:
`695ba6f9dabb7ca78dddc5161529b17ee689336f1e320d82a318449641719dc8`.
The receipt is `results/constrained_construction_graviton_dual_norm_v1`.

The T0-coordinate row of pi_h is therefore exactly

`r54(U)=sum_m h0[m] U_theta16[m] / 1432569600`,

on the saved353120-coordinate weight space, and zero on other weights and
degrees. As a covector it has the weight opposite the h0 column, but its
Spin(10) row orbit is the self-dual54 representation. Do not confuse the
name54 with a proof that an arbitrary source orbit has dimension54.

## Physical transport and inverse-dual warning

The normalized source dilation `U'=c^-16 T_c U` is the identity on theta16.
It therefore leaves this Cartan coefficient row unchanged. A full physical
spinor basis change is different: if source states transform by
`A=exterior16 R`, then `r_P=r_C A^-1=r_C exterior16 S`.
Target tensor covectors transform by the dual Sym² vector-frame map.
These are constant coordinate joins, not momentum denominators.

The older rational graviton tensor convention has G(z,z)=2, whereas the
hook physical-frame receipt sends z to physical e10 and uses half that
metric. Do not import an invariant-adjoint scalar between these conventions
without transport. The normalized intertwiner formula and inverse source/
target coordinate maps specify the extraction without such an ambiguity.

A quantized source matrix H0 is still NOT automatically this covector's
Clifford trace matrix. The support gate must use the inverse-dual bridge.
The separate reviewer derives, in its pinned input-major Clifford convention,
`F_r=H0^T/(4096 N)` for `r(X)=trace(F_r Phi(X))` and is independently checking
the one-pair, grading and selected-cell signs. This note does not substitute
that unsealed calculation for the dual bridge certificate.

## Polynomial Weyl observation and its smallest nonnull row

Use the following curvature normalization, with no factor1/2:

`R_abcd(h)=p_a p_c h_bd-p_a p_d h_bc-p_b p_c h_ad+p_b p_d h_ac`.

Set `Ric_bd=eta^ac R_abcd`, `Scal=eta^bd Ric_bd`, and

`W_abcd=R_abcd-(eta_ac Ric_bd-eta_ad Ric_bc-eta_bc Ric_ad+eta_bd Ric_ac)/9`
`        +Scal(eta_ac eta_bd-eta_ad eta_bc)/90`.

Then the full retained map `E_W=W_lin(p) pi_h` is Lorentz-equivariant,
polynomial of momentum degree2, and has output engineering dimension2.
It annihilates ordinary metric gauge shifts and pure metric trace shifts
at this zeroth observation. No inverse p² occurs in this map.

At nonnull p, write s=p² and Pi=I-p tensor p/s. The transverse traceless
projection has dimension54. On that component,

`p^a p^c W_abcd=(8/9) s² h_TT,bd`.

Thus at a unit reference momentum e, the matching transverse highest
curvature row is `(8/9) r54`. The nonzero scalar8/9 does not affect generic
row support. The full W map is polynomial; the displayed division by s²
used to recover h_TT is only a nonnull-fiber comparison and is NOT a local
inverse at the null cone. A fixed highest row alone does not define the
full global Lorentz observation module.

Because pi_h only uses theta16 and every correction in U_pm(h) starts at
theta20, `pi_h U_pm(h)=h` and `E_W U_pm(h)=W_lin(h)` for all p. This is an
exact retained-field comparison before imposing equations of motion.

## Null physical44 retention, with its scope

For nonzero null p choose q with p.q=1 and a nine-dimensional transverse
screen. For a physical transverse tracefree graviton h_ij on that screen,
Ric=Scal=0 and

`W(q,e_i,q,e_j)=h_ij`.

Thus the44 physical polarization directions are not erased by this Weyl
observation on the known lifted graviton representatives. This does not
prove that the full source quotient has exactly44 bosonic graviton degrees
of freedom, excludes extra sectors, or provides an off-shell action.
No p²=0 or Einstein equation is imposed in defining E_W or C/G_E.

Crucially, zeroth-observation metric gauge annihilation does not show that
a chosen scalar lift of a metric gauge shift lies in G_E. Every Q-descendant
observation must also vanish. The mixed10 and the genuine Spin(10)-scalar
longitudinal gauge representative require a separate audit. Raw T10 mixes
a54 component with the scalar and cannot be used as that representative.
