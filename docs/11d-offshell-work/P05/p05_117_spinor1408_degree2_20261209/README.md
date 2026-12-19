# Generic-shell 1408, Fock degree two

**What is exact here:** the signed generic 144± and 560± input restrictions of the pinned compact-highest reference, and one nonzero geometric degree-two 144 operator template. **What is not qualified:** its image as a selected native P2 column. No selected seed, physical coefficient, null row, or pole was read.

## Signed input

Use the same transposed SQPGATE1 Clifford frame as the [pinned input](../p05_117_spinor1408_input_20261209/README.md), with p = k − 2ℓ, p² = −4, and the detector-normalized v* = −(w₂∧w₆)λ₁₅/4. Split T using W = p⊥. For any X in T, write I = ιₚX and φ = I/p². The 144 inclusion at either chirality is

    L(φ) = p∧φ − J_W(Γ(p)φ)/8,
    32 P144(X) = −9 p∧I + J_V(Γ(p)I),
    P560(X) = X − P144(X).

Here J is the wedge by metric-raised Γ, acting on the spinor coefficient. The denominators 8 and 32 are characteristic-zero units. Split the 144 by applying (1 ± Γ(p)/(2i))/2 **before** L, to φ. Split the 560 by applying the same spin projector directly to its transverse bivector. Applying Γ(p) directly to the total lifted 144 bivector would give the wrong relative chirality between its two terms.

[source.rs](source.rs) checks all four sparse signed restrictions in [source.log](source.log) exactly over Q(i), represented as separate rational real and imaginary parts. It verifies the source Clifford trace, momentum contraction, chirality squares and compact highest equations, with a unit test against Dₖv* = w₂λ₃₁. The displayed sparse keys use the normalized computational vector slots, including w₆/2 for slot 6.

## One explicit degree-two operator before native identification

Fix a generic chirality for the 144. Regard its momentum contraction φ as a W-vector spinor with zero gamma trace. For α in Λ³W, set

    Y_α(φ) = P_W(ι_φ α)
    P_W = 1 − J_W (8·1 + γ_W#γ_W)^(-1) τ_W.

The insertion contracts just the vector slot of φ, retaining its spinor slot. P_W is the projection from W-two-form spinors onto their gamma-traceless 560. The inverse in this expression is explicit: (1/8)(1 − γ_W#γ_W/18). Self-dualizing the 3-form factor gives the tensor of degree two after identifying Λ³W with Λ² of the generic chiral creator spinor. In a marked basis, use the metric-dual 3-form α for each coefficient, and use creator monomials in increasing order. This template is independent of physical scalar data.

The geometric map is nonzero in either compatible chirality. In a split Fock realization of W choose three mutually orthogonal isotropic x₁,x₂,x₃, their duals, α=x₁∧x₂∧x₃, and φ=y₁⊗η with Γ(y₁)η=Γ(x₂)η=Γ(x₃)η=0. With wedge creators for x and contraction for y, take η with the first Fock bit empty and the second and third occupied, changing fourth or fifth occupancy for the opposite chirality. Then Y_α(φ)=x₂∧x₃⊗η exactly. This is a geometric witness, not a native selected-column value.

## Remaining native binding

The archived generic character gives **two** independent degree-two maps for a matching 144 and selected 560. A Casimir that only selects the 144 type cannot choose the template in this multiplicity space. The native compact mask 128 and its saved vacuum scalar do not determine that multiplicity-space choice.

To use this template as a native P2 direction, bind the signed map from Λ³W to native creator pairs (done below), then identify this geometric gamma-traceless 560 with the actual selected native vacuum 560, including a common scalar control. These may instead be supplied as signed generic generator matrices on creator pairs and on the selected vacuum plus a marked intertwiner. After binding them, expand Y_α on the four/proper-chirality input restrictions and check the independent forward native P2 number polynomial on the archived compact mask 128, transporting all generator signs and never reusing a P0 scalar as a P2 normalization. No independence or physical exclusion is claimed here.

Reproduce the source-only check from the repository root with rustc -O on source.rs and the archived device file as its sole argument. The device SHA-256 is 330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b.

## Native pair order, source-side binding

[native-pair-template.tsv](native-pair-template.tsv) applies the exact marked [pair120 table](../p05_117_remaining_D7_source_20261209/held-out-test/reduction/pair120/README.md) (TSV SHA-256 3d7e83cc25f394b3e33adcfdac886d24ebb6a8009b83c11d2661d4fadb10e24a) to each metric-dual 3-form. The screen basis for this operation is a₀, (aⱼ/2 + aⱼ₊₅), (aⱼ/2 − aⱼ₊₅) for j=2,…,5, and n=k+2ℓ in the final slot. Here a denotes the internally normalized frame. The normal orientation matches the archived p∧n=4k∧ℓ. The checker verifies the whole marked screen metric, including the final norm +4, before any tensor assembly. The scalar is c with c²=−1 and c→41224 for the archived prime 65521.

Each row records the eigenvalue sign of Γ(p)/(2c), compact dimension, creator bitmask, ambient normalized bivector slots a,b, spinor label, and exact coefficient (real_num + c·c_num)/denominator. The compact 128 is extracted by normal contraction and the section (n∧I − J_E Γ(n)I/7)/4 for I=ιₙY. The compact 432 is the difference and has only E legs. There are 954 and 996 nonzero 128 rows for negative and positive chirality, and 650 rows of 432 for each. The unsplit table construction verifies exact gamma trace, momentum contraction, and signed chirality before the compact split. This fixes the creator ordering and geometric source coefficients; it does not label which actual native center-half vacuum is the corresponding 560, transport the compact 432 into that vacuum, or qualify a native P2 row.

Compile with rustc --edition=2021 -O -C overflow-checks=yes. For the TSV, give the device file as first argument and the exact pair table as second; for source.log omit the second argument. No seed file is opened in either mode.

The checker also independently verifies the geometric calibration for the compact 432 highest. For H± = P560,±(v*) in the recorded normalization,

    4 J_(a3,n) H± = (a2∧a3)(λ15 ∓ c λ31).

Here the vector action of J is v ↦ (a3·v)n − (n·v)a3, and its spin action is [Γ(n),Γ(a3)]/4. Thus after sending H± to the appropriately marked native centered-P0 compact highest, the corresponding 432 highest is four times the same native mixed stabilizer derivative. This formula is not invariant under silently changing n to −n or switching to an unconverted pullback generator.
