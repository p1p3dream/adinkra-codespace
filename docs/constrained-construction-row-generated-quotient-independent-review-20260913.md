# Independent review of the row-generated gauge quotient

September 13, 2026. Review of
`constrained-construction-row-generated-gauge-quotient-gate-20260913.md`.
No new GPU calculation is claimed here.

## 1. The finite construction is valid

Work over characteristic-zero `R=k[p_0,...,p_10]`, without setting p² to zero.
The ordinary scalar module is finite free over R. The two fixed even
D-polynomial constraints commute with Q, so their common kernel C is a
Q-stable finitely presented R-module. The transported constraints, not their
old untransported coefficient formulas, must be used in the physical basis.

For a specified polynomial extraction E, define the right row module

`L_E = span_R {E Q_I : I an ordered square-free subset of {1,...,32}}`.

The pinned convention is

`Q_alpha Q_beta + Q_beta Q_alpha = -2 B_alpha,beta(p)`.

Consequently every word reduces to the indicated 2^32-word span. This is a
real finite completeness bound for this fixed algebra/module/extraction,
not an empirical stabilization guess. It does not bound all possible parents
or produce a useful numerical syzygy-degree bound by itself.

`G_E={u in C : l(u)=0 for all l in L_E}` is the largest Q-stable submodule
of C contained in ker E. The observation map F_E has exactly this kernel,
so `C/G_E = im F_E` as an R-module with inherited supertranslation action.
No target component ansatz or independent auxiliary coordinates are assumed.
Since R is Noetherian, G_E and the image have finite presentations, but the
present definition has not computed those presentations or gauge generators.

### Multiplication and grading cautions

For the output coordinate indexed by I,

`F_E(Q_alpha u)_I = E Q_I Q_alpha u`.

Thus the reduction is by a **right-appended** Q_alpha. Using left-appended
words, or an ordinary transpose without the correct dual-action convention,
can give wrong signs. The displayed row action is a right action and needs
no additional super-dual sign. Converting it to a left contragredient module
does require the graded antipode/sign convention.

Use weight(p)=1 and weight(Q)=1/2. The I output coordinate has parity
`parity(E)+|I| mod 2` and extraction weight `weight(E)+|I|/2`. A contraction
of two Q factors contributes one momentum and preserves total weight.
The target copies must carry these graded shifts; treating all observations
as components at one engineering height is incorrect.

Ordered PBW words need not transform as separate Lorentz tensors at each
word length: reordering can introduce momentum times shorter words. One can
instead use fully antisymmetrized Clifford words, related to the ordered
basis by a triangular polynomial change, to make the exterior-spinor tensor
organization explicit. Either convention is valid if used consistently.

## 2. This is a genuine category change, not an irreducibility result

The direct-scalar theorem assumed an invariant **submodule inside U** with
regular formal lifts of every independent undressed graviton. A generically
simple such submodule had to satisfy an absolute-charge-shell polynomial
as an identity in U, contradicting the existing formal-lift certificate.

A quotient can satisfy that polynomial only **modulo G_E**:

`(q²-a² p²) U_h belongs to G_E`,

without the same vector being zero in U. There need not be a regular local
section of C/G_E back into U. Thus the cited direct-submodule theorem does
not automatically exclude this construction. Generic semisimplicity permits
a section after localization, which is not the excluded regular formal lift.

Conversely, the definition alone does not establish that the quotient is
proper, smaller, generically simple, or physically appropriate. It can give
G_E=0 and reproduce C. When observations are suitably adjoint to a complete
set of cyclic source generators, that is an especially important possibility
to test, not an automatic reduction to assume.

The existing 27-channel multiplicity inventory may be reused only after
restricting the actual **covectors** to C in the correct invariant pairing.
A source-state matrix is not automatically the dual extraction matrix.
Equivalent copies require a multiplicity rank, not just support detection.
A generic multi-isotypic answer rejects generic simplicity for that E; it
does not reject local indecomposability or another extraction choice.

## 3. Smallest physically useful retained extraction

A bare primitive theta16 graviton extraction `pi_h:C->STF2(V)` is the
smallest obvious observation and has engineering dimension zero. It retains
ordinary longitudinal metric shifts as data. Calling the resulting maximal
invisible kernel a *physical gauge kernel* would therefore be premature.
The source still needs a trace/gauge join if the aim is a metric potential.

I recommend the slightly more structured single bosonic observation

`E_W = W_lin(p) composed with pi_h : C -> Weyl1144`,

where W_lin is the ordinary linearized Weyl-curvature operator, with two
momentum factors. This E_W is unrelated to the failed auxiliary coupling
with the same Weyl representation except through representation labels.

Reasons for this choice:

- It is a local Lorentz-equivariant polynomial map over the off-shell ring R.
- Linearized Weyl curvature kills ordinary metric gauge shifts and pure
  trace shifts. Thus pi_h can use the primitive traceless65 before a separate
  source trace-representative choice is settled.
- On the certified lifts U_pm(h), pi_h returns h: all corrective terms are
  at theta20 and above. Hence E_W(U_pm(h)) is the standard Weyl curvature
  of h, rather than an unrelated nonzero source channel.
- Restricted to the existing physical null graviton representatives, this
  retains their nonzero curvature data. The physical normalization/gauge
  comparison must be imported from the bound component conventions, not
  inferred from a common highest weight.
- No Einstein equation or p²=0 is imposed in defining the new quotient.
  This is therefore not another presentation of the completed on-shell
  scalar subquotient over k[p]/(p²).

The price is explicit: Weyl curvature also discards conformal trace data,
and retaining graviton curvature is not yet retaining precisely the full
supergravity multiplet. Descendant observations may or may not recover the
required gravitino and three-form data. A complete physical comparison must
check them, and an action/auxiliary-elimination problem remains afterward.

Freeze the FULL Spin(11)-equivariant primitive65 covector map and the full
W_lin operator. A highest-weight row and its generic Spin(10)54 orbit may
be enough for a precisely bounded support diagnostic, but not to define a
Lorentz-invariant global kernel on their own. At nonnull momentum the
transverse traceless54 part is the natural first retained observation slice;
this uses existing source fixtures rather than new theta embeddings.

## 4. The next bounded diagnostic, before a large quotient computation

1. Bind pi_h to the actual primitive theta16 embedding using the invariant
   pairing and an exact nonzero normalization. Check pi_h U_pm(h)=h with
   the saved lift identity. Do not substitute a source-state matrix for a
   covector without this join.
2. Compose with the already specified physical linearized Weyl map. Verify
   the gauge/trace annihilation and the retained physical graviton comparison
   using existing certificates where their basis conventions match.
3. At one fixed nonnull momentum, restrict these actual rows to the actual
   two-constraint C. Reuse the certified Clifford and multiplicity inventory.
4. Determine the observed multiplicity span. Start with a certified
   two-inequivalent-type witness if available: that alone rejects a generic
   simple quotient for this extraction. A positive simplicity claim instead
   needs complete multiplicity coverage/rank and all unobserved types proved
   absent. Repeated copies must be handled as spans.
5. If the row orbit already observes all of C generically, record that the
   proposed quotient gives no generic reduction. Do not materialize more Q
   words as if they could reverse the exact generic support result.

Only after a useful generic outcome should the polynomial image/gauge
presentation and singular fibers be computed. Localization and taking
kernels/images need not commute with specialization to the null cone or
origin. A rational projector or denominator-cleared generic inverse is not
a certificate of a local gauge resolution or physical massless cohomology.

The new finite construction is a valid off-shell starting category. Its
next result should concern the actual restricted observation module, not
another independently repaired small target-component system.
