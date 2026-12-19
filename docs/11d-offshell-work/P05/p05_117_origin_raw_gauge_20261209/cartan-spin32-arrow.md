# The ambient Spin32 overlap has rank 32

The internal-degree-five multiplicity differential
(55⊗Λ³Σ)[32] → (1408⊗Λ²Σ)[32] has rank **2**. Hence H²(I) has no
Spin32 in this degree. Exactness gives rank **32** for H²(A)→H²(B),
since the n=4 ordinary copy maps to zero by the archived quartic Tor gate.
The exact ambient size is now 551 + Σ_{i=3..14} dim Tor_(i,i+2)(B).
The remaining sum is not computed here. This is not a selected gauge result.

Degree-two ideal coefficients are Λ²V, and multiplication into degree
three is the unique nonzero projection onto the 1408 summand, up to
an irrelevant overall scalar. Use gamma-traceless projection Π₂.
In the increasing-pair coordinates y_ab=Γ_ab^(-1)Y_ab, the archived
90Π₂ is (90δ_IJ − 10|I∩J| + 2); see the bound finite gauge resolution.
The dual Clifford action is JΓ_aJ^(-1)=−Γ_a^T; the replay applies
the corresponding odd/even signs before the bivector inverse.

Use exact Gaussian integers and five fermion modes:
γ_{2k}=c_k+a_k, γ_{2k+1}=i(c_k−a_k), γ_10=(-1)^N.
The invariant alternating pairing has matrix J=γ_0γ_2γ_4γ_6γ_8γ_10.
The replay verifies all gamma anticommutators and that J is alternating
with Jγ_a symmetric. Consequently JΓ_{abk} is alternating. Two equivariant
input maps are the cyclic alternating tensors

    F0(x)_ab(s,u,v) = Alt ⟨Γ_ab x,s⟩ ⟨u,v⟩
    F1(x)_ab(s,u,v) = Alt Σ_k ⟨Γ_k x,s⟩ ⟨u,Γ_abk v⟩.

Repeated-index exterior gamma terms vanish. Tensorial Clifford action and
the orthonormal contraction prove equivariance. These tensors are in
Λ²V⊗Λ³Σ*, with Σ*≅Σ by J. Taking the cyclic sum rather than the full
alternating sum only drops a common factor 2. Signed Koszul deletion
is absorbed by evaluating the alternating triple in order (s,u,v)
with s entering the coefficient and u<v retained. Apply 90Π₂ and keep
its result in rotated coordinates.

With x=e₀, use rows (theta pair, bivector ordinal, spin slot)
((0,7),46,7) and ((1,6),46,7). Bivectors are zero-based lexicographic.
The exact two-column minor is [[90,−90],[0,−90]], with determinant −8100.
This proves two independent image directions, and the earlier Weyl count
bounds the multiplicity above by two. The third candidate in the replay
is redundant. No modular lift, ordinary representative or physical read
is needed for the rank.

Replay: rustc -O --edition=2021 cartan-spin32-arrow.rs, then run the binary.
