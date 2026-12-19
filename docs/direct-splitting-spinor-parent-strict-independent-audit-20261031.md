# Independent low-type audit of the strict parity-shifted spinor parent

The tested parent is `Pi(S*) tensor C_sigma`, with
`C_sigma=ker M_sigma intersect ker N_old` over the split generic-null
DVR `O`. Its image map is `L_D(psi)=D^alpha psi_alpha`, followed by
`Fhat`. The parity shift is essential: since `{D,Q}=0`, it makes this
odd differential an even intertwiner of the right-supercharge action.

The scalar witness pairs the old dual-`D` index with the source-spinor
index of `y4-y2` using the invariant delta, then applies the signed
charge-dual transport `T`. Every `y_k(alpha)` is in the complete
scalar-source Morita type `16`, on which both constraints vanish over
`O`. The old raw right-wedge scalar coefficient is `-99/4 b`. On this
even-`N=2` source the active Fock factor is physical `128`, hence odd;
left radical `D` carries the active parity `Pi_active=-1`. The left-`D`
coefficient is therefore **`+99/4 b`**, not `-99/4 b`. This is a unit
multiple of the primitive old scalar source. The corrected probe
receipt is SHA-256
`7fcac0f88f5329ae1a390bbc722c44180ad930a3de6069196d36f46ad2a430ba`.

The first odd-`16` source is
`psi_D=sum_i (C Gamma_Hi)_(D,alpha) X_i`. Each of the nine `X_i`
coefficients belongs individually to the complete scalar-source type
`9`, hence to `C_sigma`, for either branch. The `C Gamma_Hi` dual
spinor/vector coupling passes all 36-generator Lie identities. The
second source couples a scalar in the complete type `1` to the
external spinor. Its radical two-form is the physical `84` tensor
constructed from `Hrad Gamma_[ijk]`; the bound implementation uses
`C Gamma_6` on the radical block, a nonzero scalar multiple of
`Hrad`. Its skewness, full 36-generator 84-to-84 Lie covariance, and
external spinor bridge are checked exactly. Thus this second source
also lies componentwise in `C_sigma`. The two projected odd-`16`
outputs have support 64 each and an exact nonzero Gaussian minor
`9400891777548445995343408005120000`.

Both outputs have leading radical PBW degree `N=2`. The pinned old
`N=2` to `q²=36` overlap constants `9/512` and `1/2048` are nonzero,
and `Fhat(1)` is supported on this two-copy high sector. The exact
minor therefore remains rank two in the old odd-`16` image. The
`Fhat(s)` scaling identity expresses every higher even-`N` old
odd-`16` image as an `s`-multiple of an `N=2` image, while `N=0`
contains no type `16`. The two strict outputs generate the old
odd-`16` image modulo `s`; Nakayama yields equality of their integral
image lattices. The scalar unit similarly yields equality of the
scalar lattices. The old nonzero incoming radical map into that scalar
line survives, so the strict spinor image has no invariant physical
`44+84|128` quotient over this DVR.

This is a no-physical-head result only for the stated strict spinor
carrier. It does not exclude other spinor parents, compensators,
equation kernels, modified laws, an action, or a global irreducibility
theorem.
