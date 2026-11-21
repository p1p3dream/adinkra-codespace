# Finite stopping grade for the scalar-led diagonal source

For the particular scalar-led coupled-parent ansatz, write the source at momentum `p=t p₀` as

`U(t,θ)=Σₖ₌₀¹⁵ tᵏ U₂₊₂ₖ(θ)`,

where `U₂₊₂ₖ` has exterior spinor degree `2+2k`. The superderivative is `D(t)=D₀+tD₁(p₀)`: `D₀` lowers theta degree by one, while `D₁` raises it by one. At order `tᵏ`, the projected equation is therefore

`P₃₂₀[D₀U₂₊₂ₖ + D₁U₂ₖ]=0`,

with `U₀=0`. The same argument holds coefficientwise for `p₀=v₁+s w₁` when the source coefficients are polynomial in `s`.

There are 32 odd spinor coordinates. Thus `U₃₄=0`, and `D₁U₃₂` has theta degree 33 and vanishes identically. **Checking the recurrence through `k=15` is a finite all-orders test for this diagonal ansatz.** It is not an induction from several low grades; every intervening recurrence must still be solved or obstructed.

This stopping grade is specific to a source that begins at theta degree two and follows the displayed diagonal. It does not cover other homogeneous source components, derivative-mixing constructions, changed parents or unrestricted common-parent modules. It also does not make the old source constraints or intrinsic physical image visible at the short jet: those operators can produce higher powers of `t` from the finite source because their superderivatives contain momentum terms. The previously established earliest possible orders remain `t¹⁴` for `M_sigma`, `t²³` for `N_old`, and `t¹⁶` for `Fhat` acting on the raw scalar ladder.

The practical implication is a definite stopping rule, not proximity to irreducibility: this one formal projected-equation branch can be finished by a finite sequence of at most 16 graded equations, after which source-constraint, physical-image and gauge tests remain separate.
