# Pinned Weyl 1144 probe and transverse detector

This is characteristic-zero source algebra. No ordinary 352-row comparison, seed, physical coefficient, or prior rank panel is used.

## Marked frame and unit probe

Write wᵢ for the archived SQPGATE1 vector words. For the checker use aᵢ = wᵢ/2 for i in {0,6,7,8,9,10} and aᵢ = wᵢ otherwise. Decode the archived Clifford region starting at byte 72 using the established factor two and transposed spin labels, then apply these vector-slot scalings. The complete anticommutator table yields (aᵢ,aⱼ)=1 for the reference slot pairs 0↔0, 1↔6, 2↔7, 3↔8, 4↔9, 5↔10, and zero otherwise.

Let k=a₁, ℓ=a₆, x=a₂, E=⟨k,ℓ⟩⊥. Let C be the Weyl tensors in the contravariant pair conventions, antisymmetric in each pair and symmetric under pair exchange, satisfying Bianchi and zero Ricci contraction. The pinned probe is

    v* = (ℓ∧x) ⊗ (ℓ∧x) = (w₂∧w₆) ⊗ (w₂∧w₆)/4.

There is no extra symmetrizing factor. It has boost weight −2 when k has weight +1. It obeys the Weyl equations because ℓ and x span a totally null two-plane, and the bivector is decomposable. The global B5 highest reference is instead (k∧x)⊗(k∧x), with conventional weight (2,2,0,0,0). The detector for fixed k is contraction on the first and third legs followed by projection in the remaining legs:

    Dₖ(R) = (π ⊗ π) R(k,·,k,·),  π : k⊥ → k⊥/k.

The use of k in the contravariant tensor means contraction via the signed metric. Pair antisymmetry puts both remaining legs in k⊥, pair exchange makes the output symmetric, and the full zero-Ricci equation implies zero screen trace. With the marked complement E this is the transverse symmetric traceless module S²₀(E), dimension 44 (the screen itself is nine-dimensional). Dₖ(v*)=x⊗x with coefficient +1. The section H ↦ (ℓ∧·)⊗(ℓ∧·) applied to H is Spin(E)-equivariant, since it is obtained by fixing ℓ; it is not asserted to be a little-group splitting.

Null rotations preserve k and act trivially on its screen quotient, so Dₖ is equivariant for the fixed-vector little group. Over the split characteristic-zero model, the lowest boost grade in C is −2, exactly the 44 consisting of the displayed ℓ-insertions. The opposite null rotations annihilate this grade. Irreducibility of the B5 module and PBW then give that the quotient by positive null rotations is precisely this lowest 44, hence the detector is unique up to scalar among fixed-vector little-group maps to the trivial-null-rotation screen 44. This assertion does not include the ray stabilizer at boost weight zero: under the actual boost the detector expression has weight coupling two marked k legs. It also does not calibrate a physical detector or imply any equation-image nonvanishing.

## Actual generic restriction and signed projections

At the reference generic shell p=k−2ℓ, set n=k+2ℓ and W=p⊥. Then p²=−4, n²=+4. The marked ten-vector frame in W has slot 0 equal to w₀/2; slots 1–8 are (wⱼ+wⱼ₊₅)/2 then (wⱼ−wⱼ₊₅)/2, j=2,3,4,5; the final slot is n. Its diagonal metric is (1,1,−1,1,−1,1,−1,1,−1,4) and it has p∧n=4k∧ℓ. These signed formulas, not a Euclidean identification of all ten slots, are used below.

Counting legs in W gives the actual restriction, with independent tensor descriptions:

- The electric sector R(p,·,p,·) is symmetric traceless on W and has dimension 54. Its lift to C is the two-p component plus the unique Kulkarni Ricci correction in the all-W component.
- The one-p component is a trace-free cyclic hook on W. From W⊗Λ²W subtract the total alternation Λ³W and the vector trace, leaving 450−120−10=320. The vector trace is onto on the cyclic kernel, as witnessed by g_ab v_c−g_ac v_b.
- After subtracting those two sectors the remaining all-W Weyl tensor has dimension 825−55=770.

Their D5 highest weights are respectively (2,0,0,0,0), (2,1,0,0,0), and (2,2,0,0,0), witnessed abstractly by x₁², x₁⊗(x₁∧x₂) and (x₁∧x₂)² for isotropic positive-weight basis legs x₁,x₂ in W. The computed Weyl dimensions agree with the actual tensor dimensions, so these are the irreducible branches, with no additional scalar branch.

For the fixed probe put P=p∧x, N=n∧x, H=x⊗x and K=g_W#∧H in the Kulkarni convention K_abcd=g_ac H_bd+g_bd H_ac−g_ad H_bc−g_bc H_ad (using the raised metric for contravariant coefficients). Its Ricci contraction on W is 8H. The exact restrictions are

    v*_770 = N⊗N/16 − K/32
    v*_320 = −(N⊗P + P⊗N)/16
    v*_54  = P⊗P/16 + K/32.

In particular the electric double contraction is H, not −H or a scaled H. The two-p component has Ricci −H/4, canceled by +K/32. The mixed component has no double contraction and is separately Ricci-free. Adding the signed components recovers the original probe because ℓ=(n−p)/4. All three components are nonzero.

## Reproduce

Compile check.rs with rustc --edition=2021 -O -C overflow-checks=yes and pass the immutable device file results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin, SHA-256 330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b. The check log verifies the marked metric, 136,125 ambient detector equivariance identities under all 45 fixed-null generators, tensor symmetries, branch contractions and traces, compact highest equations, Weyl dimensions and literally signed 128-scaled branch coefficients.
