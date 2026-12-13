# Standalone 117: opposite-momentum kinetic test

**Decision:** a generically nondegenerate graded self-adjoint Ward form is possible. A regular perfect field/equation comparison for the actual matched 117 is not. More strongly, no regular kinetic of this kind preserves *both* the 256-state nonzero-null spectrum and its nonzero ordinary first normal. The obstruction is on the smooth nonzero-null orbit. It uses no speculative raw vertex complex.

## Contract and data

Work in characteristic zero under the ordinary polynomial comparison and the documented standalone-117 selected-copy identifications. The local normal ring is the DVR with parameter δ at p=k−2δℓ, k nonzero null. Reversal p↦−p fixes δ. Denote the gauge-quotiented selected field lattices by F± and the matched strict equation lattices, with the archived equation parity shift, by S±. D±:F±→S± are even. A candidate is a regular even Ward map Φ₊:S₊→F₋^∨ with the opposite partner; its kinetic is K₊=Φ₊D₊ and K is graded reciprocal between opposite momenta. The dual is the graded **linear** dual, not Hermitian conjugation. Requiring just the Ward identity on K does not evade the test if K=ΦD with regular Φ: D is an isomorphism generically, and the resulting Ward identities for Φ extend by torsion-freeness.

* The [standalone copy and gauge lifts](../p05_full32_standalone_117_irreducible_wave_carrier-20261205.md) and [transport on both saturated lattices](../p05_full32_standalone_117_punctured_null_review-20261208.md) bind **one** cyclic copy, not the full 117 isotype. The actual free rank is 73,400,320. D has 73,400,064 unit Smith factors and 256 factors δ. P=ker D₀ and C=coker D₀ on the trait are both the simple active 256-dimensional module, linked by x↦[Dj/δ]. Here C denotes the *trait* first-normal quotient, not the vertex module of sections.
* In the [signed-frame trial](frame/README.md), the archived selected field and its actual equation were transported to −p, not replaced by the ordinary complex. An exact row involving the active term, radical wedge and normal contraction has numerator −4479281783754708302461418822129589757378560 at plus and its negative at minus over the common denominator 458961804539403569549767. Omitting the sign flip gives a different numerator. It is a frame control, not a claimed kinetic coefficient.
* In the [independent reversal and swap check](dual/ordered-swap-audit.md), the compact exchange fixes the trait and interchanges the two actual radical labels a=e₀ and b=e₁₅. A Spin lift carrying p to −p fixes both label lines up to nonzero scalars. The selected lattices are stable under the compact exchange; the opposite field is the Spin transport of the same copy. Both properties use generic equivariance and the actual saturated intersections.

## The smallest decisive test

Use only a,b. They satisfy a²=b²=0 and ab+ba=κδ, with κ=+2 or −2 at the two momenta. Write T=ab. The archived [ordered-product argument](../p05_full32_cartan_ordered_product_swap-20261203.md) is a lemma about a simple Smith crossing. **The older signed rank defect for a larger field space does not transfer by restriction.** Instead apply the following steps to the bound selected lattices.

On H=ker T₀/im T₀ of the field define L[x]=[Tj/δ mod δ] for j lifting x. The identity T²=κδT gives a well-defined L²=κL. It commutes with the active algebra, and compact exchange takes L to κ−L. The radicals kill P and C: the odd graded commutant on the simple active Clifford space is zero. With U=im D₀, put
```
m = dim(P ∩ T₀F₀),       d = rank(C → T₀S₀/T₀U).
```
Each is 0 or 256 by active simplicity. The first-normal isomorphism and D-equivariance give d=0 iff L preserves the image of P in H. If m=256, that image is zero, so d=0. If m=d=0, L acts on the simple image by a scalar λ with λ²=κλ. Compact exchange gives 2λ=κ, impossible (resultant −4 for either sign). Thus (m,d) is (0,256) or (256,0). Since the two ordered-product ranks differ by d−m, their absolute difference is **256**. Reversal of charge labels preserves rank and graded duality reverses ab to ba up to sign; ba=−ab at null. The same absolute difference therefore holds for the actual source S₊ and target F₋^∨ of Φ. No selected sign or radical preimage was assumed.

An intertwiner of corank c can change the ordered-product rank by at most c: compare both ranks with that on its invariant image. Hence every regular Φ has **null corank at least 256**. No perfect Ward comparison exists, before imposing reciprocity. For a generically invertible Φ,
```
ordδ det K = ordδ det Φ + ordδ det D ≥ 256 + 256 = 512.
```
Generic singularity instead gives zero determinant. This bound is not an assertion that 512 is attained. The [Rust receipt](selected-ward-test.json) binds the inputs, enumerates both possible branches and checks positive and negative presentations of the two-charge algebra; the small exterior-order controls are not used as a substitute for the selected lattices.

## Consequence for a physical quadratic action

Reciprocity gives (Φ₊,₀ U₊)(P₋)=0. Restricting a covector to P₋ therefore induces C₊→P₋^∨. Composing it with x↦[D₊j/δ] gives exactly the kinetic first normal on P₊×P₋: on lifts its value is [K₊(j,l)/δ]₀. This explains why it is a physical normalization test rather than just a null rank test.

* If that pairing is nonzero, the induced map is an isomorphism by active simplicity. Then ker Φ₊,₀ lies in U₊, so nullity(K₊,₀)=256+nullity(Φ₊,₀) is **at least 512**. These extra null field directions are in the already gauge-quotiented space. Nonzero alone does not fix the numerical ordinary normalization.
* Conversely, if K has exactly the 256 physical null fields, ker Φ₊,₀ meets U₊ trivially. Its projection to C₊ is then an isomorphism by the corank bound and dim C₊=256. The induced first-normal pairing must be **identically zero**. Both extra fields and a vanishing first normal are also possible; the alternatives are implications, not an existence classification.

See the [independent proof](dual/physical-dichotomy-audit.md). A conventional kinetic reproducing the selected equations would need the original null kernel **and** its ordinary nonzero first normal. It cannot do both on these modules.

## What a weaker pairing can do

The [generic sign and descent argument](generic/README.md) gives symmetric transported forms on each of the two geometric 560 sheets; it uses the oscillator parity for the charges and twisted little-group duality on the multiplicity spaces. Linear descent gives generic opposite-momentum graded reciprocity. Composing that generic form with D⁻¹ gives a rational Φ. Multiplying by a common invariant polynomial in the norm clears all divisorial denominators, compatibly at p and −p; reflexivity extends the map to the matched sheaves. The resulting map is regular (no inverse momentum in the resulting morphism), generically nondegenerate and graded reciprocal. This is an existence construction, **not** an exhibited polynomial matrix in a raw free gauge frame. Clearing factors cannot turn it into a perfect comparison; in particular multiplying by a power of δ can destroy a first-normal read. No exact selected elementary factors for that weak Φ have been measured.

## First constraint on any repair

Adding a *separately equivariant, directly split, algebraically removable* auxiliary block cannot cancel the test, even if the proposed pairing mixes blocks. Its unit equation symbol identifies its own field and equation charge modules at null. Opposite transport and order reversal therefore make its two product ranks equal. Ranks add under direct sum, leaving the absolute mismatch 256. A change of basis cannot fix it either. A candidate repair must change a tested hypothesis, e.g. the nonsplit charge representation on fields/equations, rather than append such spectators.

A control illustrating the cost of changing spectrum is the hyperbolic completion: adjoin the opposite dual equation fields and the graded adjoint equations. The off-diagonal evaluation pairing gives the Hessian of the cross term ⟨multiplier,D field⟩ without division; its kernel on the nonzero-null orbit is P plus the opposite dual cokernel, dimension 512. This is not a repair with the original 256-state spectrum.

**Scope boundary:** 329,273 is the length of the matched vertex defect; 583 is ordinary field H³ at zero; 256 is the selected wave at *nonzero* null momentum. Neither vertex number enters the Ward test. It does not compute the raw selected cohomology at zero, rule out different auxiliary or gauge presentations, or revoke the selected irreducibility result. The 13 vertex relation tests were not rerun.
