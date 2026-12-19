# Raw curve evaluation versus compact projection

Use the literal fixed column λ*=r+a, r=e₀+e₇, a=e₂₄+e₃₁ in raw seed coordinates, without an opposite fixed-label phase on λ*. In [the signed curve](README.md), δ=(1−s²)/2, X=[[0,−A],[δA,0]], U_±=(I±X)/s and U_±⁻¹=(I∓X)/s. The SQPGATE1 block A sends a to r in the upper block and r to −2a in the lower block. Consequently

    U_+⁻¹ λ* = (2/s) r + ((2−s²)/s) a,
    U_-⁻¹ λ* = s a.

Both are separate rescalings (the latter sets the radical part to zero). For a polynomial λ-piece of fixed radical/active bidegree (j,k), its value at these arguments is the one-point value at λ* multiplied by (2/s)^j((2−s²)/s)^k or by 0^j s^k, with 0⁰=1. This applies only when the bidegrees are separately available. It handles the λ argument for the unaveraged pullback; it does not dispose of the separate θ transport, charge transport, or of changing λ by the opposite label phases.

For a genuine compact conjugation, write V=raw Γ₂−2 raw Γ₇ and W=raw Γ₃−2 raw Γ₈. The checker verifies V²=W²=−2I, VW+WV=0, and VW commutes with both longitudinal slashes. They are orthogonal equal-length real compact transverse axes in this presentation. The compact Spin element c=(I+VW/2)/sqrt(2) is the rotation through a right angle in this plane, cVc⁻¹=W. The exact rational conjugation is checked using (2I+VW)V(2I−VW)=8W. Thus replacing U by cUc⁻¹ replaces A by the upper block A' of W. On the same λ*, A'a=−e₁₁+2e₁₂ and A'r=e₁₉−2e₂₀ in their respective blocks. The conjugate inverse gives radical r±A'a and active a∓δA'r before division by s, not separate rescalings. This demonstrates why the compensated compact average cannot be reconstructed termwise from one-point bidegree rescaling. A separate full equivariant orbit reconstruction or an independently proved cancellation could change the conclusion about what data suffice for a specified projected expression; neither is assumed here.

[Exact Rust check](evaluation.rs), [output](evaluation.log), original SQPGATE1 SHA-256 330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b. No physical evaluation, no repeated run of the previous curve controls.
