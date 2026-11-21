# P04 mixed-auxiliary degree-(0,1) closure witness

**Scope.** This is an exact cancellation witness for the archived P04
old-fermion to old-fermion defect, modulo its fixed gauge presentation. It is
not an off-shell 11D supergravity construction. The old-old component laws
remain frozen. The new bosonic auxiliaries enter through constant
Lorentz-equivariant maps \(X\) and momentum-linear equivariant maps \(Y\).

The relevant possible irreducible auxiliary representations are finite:
\(S\otimes(V\otimes S)=V\otimes\bigoplus_{k=0}^{5}\Lambda^kV\), giving the six
exterior forms and five tracefree hooks recorded in the complete B5 inventory.
Each displayed composition is the symmetrized charge product
\((Y_\alpha X_\beta+Y_\beta X_\alpha)\) in the archived P04 normalization.

## Exact mixed witness

Exterior-form auxiliaries of dimensions 11, 55 and 165, and tracefree-hook
auxiliaries of dimensions 65, 429 and 1430, suffice jointly. The exact
37-coordinate equality is

\[
R_{\rm frozen}
=\sum_{A\in\{11,55,165,65,429,1430\}}(YX)_A
 -\frac{1995}{1936}G_{\rm left}
 -\frac{57}{16}G_{\rm right}.
\]

The full rational coefficient matrices for the six terms are in the solution
receipt below. All 37 coordinates reconstruct exactly with common denominator
38,720. Consequently the **total** auxiliary correction is gauge-preserving
and cancels the frozen defect in the P04 gauge quotient. Individual products
need not each descend; their gauge-nonpreserving parts may cancel in the sum.
Replacing every displayed \(Y\) by \(-Y\) supplies the actual correction
\(-\sum_A(YX)_A\), whose sum with \(R_{\rm frozen}\) is gauge-valued.

For the displayed solution, the six coefficient matrices have ranks
\((2,2,2,1,1,1)\). They therefore factor through two copies of each exterior
form and one copy of each hook, nine auxiliary copies of total dimension
2,386. This is a copy count for the displayed solution, not a global minimum.
The exact search over the screened nine irreps found no admissible subset of
five or fewer irrep **types** in their combined linear span; the six-type set
above is the first successful subset in that finite search. This does not
establish minimal dimension or copy count among all possible solutions.

The decisive additional channel is the hook \(H_3\), B5 highest weight
\([1,0,1,0,0]\), dimension 1430. The forms and first two hooks plus gauge
lifts have raw rank 36 in the 37-coordinate P04 space; the frozen class raises
it to 37. Their primitive left separator evaluates to \(-27\) on the frozen
class. Adding \(H_3\) raises the auxiliary-plus-gauge rank itself to 37.
\(H_3\) alone has no gauge-preserving correction, so **mixing** is essential.

## Representation and convention controls

The \(H_k\) source projection is the integral multiple of the standard
metric/wedge/trace Young projection on \(V\otimes\Lambda^kV\). For \(k=2,3\),
exact alternation, zero full-wedge, and zero metric-trace checks pass. The
source tensor \(T\) is the metric-raised old-vector coordinate times the
equivariant charge bilinear \(C\Gamma_{[k]}\). Since wedge, trace and metric
are invariant, the projected \(X\) is Spin(11)-equivariant. The four return
maps use Clifford products and invariant metric contractions, hence are
equivariant. An exact return-map minor has rank four, matching the B5 Hom
multiplicity. The typed auxiliary is the **dual** hook subrepresentation of
\(V^*\otimes\Lambda^kV^*\); old vector-spinor and momentum indices are primal.
For each of \(k=2,3\), all 55 Lie generators have exact sampled X/Y covariance
checks, including boosts, and the wrong primal-auxiliary convention is caught.
Each individual composition reconstructs 1,500 selected-coordinate holdouts.

The exterior form terms use their separately sealed dual-form covariance and
Hom screens. A one-cell mutation in the mixed rank separator and in the
37-coordinate reconstruction is detected.

## Remaining gates

This fixes only the old-old P04 closure block at engineering degrees
\(\deg X=0,\deg Y=1\). It does not provide the other supercharge blocks,
the auxiliary-auxiliary law, full anticommutators, field equations, action,
gauge complex, or an irreducible off-shell multiplet. Those must be solved
before promoting the candidate to a physical 11D supergravity formulation.

The next gauge-descent screen is already nontrivial: the displayed \(X\) does
**not** annihilate the old gravitino gauge image. At nonnull \(p=e_0\), the
joint image of \(X_\beta K_F\) over charge \(\beta\) and gauge spinor has
exact rank 352. Thus a version with no auxiliary gauge or constraint does not
even make \(Q\) well-defined on the fixed old gauge quotient. Any compatible
auxiliary gauge image must contain that 352-dimensional image and itself be
preserved by all supercharges. This necessary condition is separate from the
successful old-old defect cancellation. The exact gauge-image receipt is
`results/direct_splitting_p04_aux_mixed_h3_20261031/gauge_image_receipt.json`,
SHA-256 `267141dacf76a296c707c87012a3a8e32c20c7de4528200e94ba3eca581a5895`.

There is also a representation-independent boundary: if a momentum-independent
map \(X_\beta:V\otimes S\to A\) obeys
\(X_\beta(p\otimes\epsilon)=0\) for every \(p,\epsilon\), then it vanishes
on every decomposable tensor and hence \(X_\beta=0\). Thus **any** nonzero
constant \(X\) in this gauge presentation requires an auxiliary gauge image,
an auxiliary constraint, or a changed old gauge presentation. This is not a
general no-go for derivative-dependent \(X\).

For the **minimal** candidate auxiliary gauge image
\(K_A=\operatorname{im}(X K_F)\), the next exact diagnostic finds that
\(Y_\alpha K_A\) does not land in the fixed old gravitino gauge image. At
\(p=e_0\), its projection onto the 320-dimensional old-fermion gauge quotient
has rank 320 at two exact primes. This blocks direct gauge descent with only
the fixed old fermion gauge. A correlated new fermionic gauge graph or changed
quotient remains possible, but none is constructed here. The result is
recorded in `results/direct_splitting_p04_aux_mixed_h3_20261031/y_gauge_rank.json`
(SHA-256 `fb6b87993398d93256aa3f151749af43cf03fbfb3f7a8ff767aec404f4f8119a`);
an independent dense-gamma replay and two-prime rank audit are in
`results/direct_splitting_p04_aux_mixed_h3_20261031/y_gauge_independent_audit.json`
(SHA-256 `8d8830e4463142d42bd379d66838a84fb2d18e019e4d1df413b20f7b8dcbf6a3`).
The rank-352 source gauge image was independently checked in
`results/direct_splitting_p04_aux_mixed_h3_20261031/gauge_image_independent_audit.json`
(SHA-256 `712ffe8a614f86880d4ceba3ace81587f5a6954665a13214cf25d2b769b48fc7`).

## Reproducible receipts

- Complete X-source irrep inventory:
  `results/direct_splitting_p04_auxiliary_x0_inventory_20261031.json`,
  SHA-256 `9356e7a78a3632bf3f4cf7f42dc23d2368a4826c8588a857368b10cef92317dc`.
- Hook projector: `scripts/offshell11/p04_aux_hook_projector.py`, SHA-256
  `88ad40293148b4bca17400ecabd6dbb5f04ab4c41094aa1e394dde72c7daeaac`;
  H3 projector receipt SHA-256
  `9ca1cb0f38166b42b68ece0d6e84fe99321c4b4ab2b99ea2864022c07b719e9a`.
- Hook composition: `scripts/offshell11/p04_aux_hook_degree01_screen.py`,
  SHA-256 `1654029ea41e335016afbd6f31cc1c4b215ce2f63e05f90e1884ef84e68bede5`;
  `results/direct_splitting_p04_aux_hook3_20261031/composition_receipt.json`,
  SHA-256 `f18274aea31bf916f4f8e36d129f3887e2be43417c69350b2ffedf9ea22832c6`.
- Typed hook covariance: `scripts/offshell11/p04_aux_hook_variance_canary.py`,
  SHA-256 `9763f2f8180a2cb8cc45ae58a2c2cef31da01150b52c6fca75d12c2c155d6f56`;
  H2 receipt SHA-256 `a463c984cd05d22b2161a12da01cddda9c355701135cb8c775f95dd1d5948543`;
  H3 receipt SHA-256 `afb2bb725c81d1f7a4f7ba3761f1aad46af8054b90ef0cf71f1df8793460330e`.
- Mixed rank: `scripts/offshell11/p04_aux_mixed_span_gate.py`, SHA-256
  `7eb203db183976bb483e23dd9bd7dc3e70ea7b550c9db268b3dfe80ff99d67e6`;
  `results/direct_splitting_p04_aux_mixed_span_20261031/receipt.json`,
  SHA-256 `df7f633da5d0ff193a1c7136027bd472fba0515327e39268137cffa0397f8394`.
- Explicit mixed solution: `scripts/offshell11/p04_aux_mixed_h3_solution.py`,
  SHA-256 `5d75d336bd885fce4952198324eecc446a228f7fe12ded2767c4cb3afe97a3ac`;
  `results/direct_splitting_p04_aux_mixed_h3_20261031/solution_receipt.json`,
  SHA-256 `c12738e2a9949015e5cee73e094fffb02de15a786cf78f49897db670feb49fe4`.
- Independent mixed-rank audit SHA-256
  `fa6bc53805645329465a9d7f159e64e28e5c844335e7a571c1b1849dc3eab207`;
  independent H3/mixed audit SHA-256
  `609f4c3b6234ff94abb473e2681bd1c6b1813887e666a78278ec9147016017e5`;
  independent exact-solution audit SHA-256
  `ec9fe7122df92de41a7335254f3cc9edddb7cf9d34758b825024fca999313992`.
- Independent typed H3 proof:
  `docs/11d-offshell-work/P04/hook1430-typed-composition-independent-audit-20261031.md`,
  SHA-256 `5b2967dfb5bb3ad3d2048ea5e8a7d2ff182bb4f107ba5c04af66997741dcd4fa`.
