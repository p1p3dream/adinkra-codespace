# Ordinary transverse-128 read for the matched standalone 117

This is a null equation quotient comparator and an exact coordinate detector. It does not construct the geometric 1408 input, claim a regular selected representative at the vertex, or evaluate a new site.

## Exact literal ordinary control

Use the archived unramified covector k=(e0−e1)/2, with literal 0-based vector-major indices in the full 352-component vector-spinor slots. The Rust replay binds the ordinary Euler archive `EQSUSYP1` (478137027af1a25e2582b7519317a6786700c3f84e45b12c4f3385320bd14b3e), and the [ordinary Smith receipt](../p05_full32_ordinary_unramified_smith-20261203.json) (6990913c619d00d0b0c74f7f1c7442bb6a38910addbab9055c39d681253770c0). Let n = −e65+e96 and z = −2e65+2e96.

- n is a literal field cycle and a left null vector of the full ordinary fermionic Euler matrix at k. It is not a gauge vector: its two entries are transverse while the gauge image has only vector indices 0 and 1 at k.
- z is `(KF[0]+KF[1]) n`, twice the raw unramified first-normal equation response. This is the declared normalization of this comparator, not a universal first-normal normalization. z satisfies the full ordinary Noether condition. Its class is nonzero since n annihilates all Euler boundaries and n·z=4.
- The normalized equation read is `rho(z')=(-z'[65]+z'[96])/4`, so `rho(z)=1`. It is gauge-independent on the actual fermionic equation quotient. The archive identifies that quotient with the 128-dimensional transverse gamma-traceless gravitino. The modular pivot solve merely proposes n; its left and right null equations, Noether condition and pairing are checked with the literal integer matrices.

Run from repository root, using an external build target if desired:

```sh
D=docs/11d-offshell-work/P05/p05_117_spinor1408_ordinary_read_20261209
cargo run --offline --release --manifest-path "$D/Cargo.toml" --bin p05-spinor-ordinary-control -- \
  results/component_susy_euler_polynomial_v1/device.json.bin \
  docs/11d-offshell-work/P05/p05_full32_ordinary_unramified_smith-20261203.json
```

Output matches `ordinary-spinor-control.json`. To change null frames, use the same ordinary and minimal comparison transport together; do not read literal indices 65 and 96 in a different frame without that transport.

## Lift the read to the actual matched quotient

Let `C117(k)=S117(k)/D_k E117(k)` be the matched punctured equation quotient, and `j` the isomorphism to ordinary minimal ghost-four cohomology, followed by the inverse of the specialized ordinary comparison `Phi(k)_*` when component coordinates are wanted. The [punctured review](../p05_full32_standalone_117_punctured_null_review-20261208.md) and [first-normal naturality](../p05_full32_cartan_first_normal_naturality-20261203.md) justify this isomorphism under their archived comparison and descent hypotheses. In particular it is not an assumed isomorphism on the entire ambient ideal H4. The requested detector is `rho ∘ j`. The finite polynomial circuit `Phi(k)z` is a literal ambient cochain comparator, with no new expanded coefficient table required to define it. The corresponding matched class is `j^{-1}[z]); this by itself does not supply a materialized cochain in S117.

If an equivariant evaluation on a fixed 1408 input is known a priori to have spinor value in the span of [z], the scalar read `rho ∘ j = 1` is sufficient. If that input direction is not bound, use the full equality `F(k)−Phi(k)z=Q_k b` in the ordinary complex, or choose the properly transported target first. A component detector alone does not equate arbitrary 128 polarizations.

## Independent active-charge comparator

Use the archived [unit A234 equation comparator](../p05_full32_pure_spinor_three_form_first_normal-20261203.md): `u=Phi(k)a#` and `rho84([u])=1`, with `rho84` killing all ordinary boundaries. Take a rational active charge `q` with `q²=κ Id`, κ nonzero, for example a sum of two paired split generators whose anticommutator is nonzero. The Clifford relations give that square on the actual ambient complex. Since q anticommutes with the differential, preserves closed cochains and their boundaries, and preserves both standalone matched lattices and their boundary image, it induces the same charge on the ordinary and selected quotient via inclusion. No off-shell component supersymmetry or charge-equivariance of the circuit representative Phi is needed.

The charge-derived literal ambient comparator is `u128=q u`. It is closed and non-boundary, because q is invertible on classes; it belongs to the fermionic 128 by parity. A corresponding normalized detector on ordinary equation cohomology and hence on C117(k) is

```
rho128([x]) = κ^(-1) rho84([q x]).
```

Its value on [u128] is exactly one, even if q acting back on a general 128 state has both 44 and 84 components. For a field-based comparator, the same regular odd charge has sign `beta q = −q beta` on the first normal, by applying `D q = −q D` before dividing a lifted cycle's differential by the normal parameter. Directly using the equation comparator avoids that sign conversion.

The charge-derived target and the literal z above are two valid normalizations of potentially different polarizations. No coordinate equality between them is asserted. The remaining concrete work for a numerical candidate read is to bind its evaluation direction to one of these targets and provide a literal candidate cochain or a boundary witness in the common chart. The archived cohomological inverse does not supply an expanded sparse covector on a not-yet-fixed 1408 span.

## Exact gamma bridge from the 1408 input archive

The two CPU checkers use the actual H1760MJ1 physical gamma and charge arrays, the SQPGATE1 coefficient gamma arrays, and the first two literal ordinary Euler blocks. In the physical coframe, use (k=(e^0-e^1)/2), (ell=-e^0-e^1), and (kcdotell=1). Let (P_T) project onto the transverse coframe. The field polarization from a gamma-traceless two-form spinor (v) is (u=Gamma(k)P_Tiota_k v), not the covariant ordinary equation row. Antisymmetry puts (iota_k v) in (k^perp). Removing its longitudinal (k)-factor and applying the Clifford relation gives (k!!!/,u=0) and transverse gamma trace zero. At the negative extreme (iota_k v) alone is in the opposite spinor half and is a possible quotient model, not the literal physical field cycle here. A section on physical transverse gamma-traceless (u) is (v=ellwedgeGamma(ell)u/2): its gamma trace vanishes since (Gamma(ell)^2=0) and (Gamma(ell)) anticommutes with the transverse gammas. Its field image is exactly (u) by ({Gamma(k),Gamma(ell)}=2). In contrast the Euler image **at the null momentum** is zero on every such field cycle. The ordinary equation comparator used here is the *divided normal*, in twice the archived unramified derivative scale, (C(Gamma^0+Gamma^1)u) on this transverse traceless polarization.

For (u=-e_{65}+e_{96}), the above section is the real input ((e^0+e^1)wedge(e^2otimes s_{16}+e^3otimes s_{17})). The signed field and equation images are verified on all 352 coordinates; the normal equation output is the previous (z=-2e_{65}+2e_{96}). Both literal Euler gamma blocks agree entrywise with (CGamma^{a p b}) for a total of 247,808 entries.

The separate marked isometry transports the [input worker's SQPGATE1 unit reference](../p05_117_spinor1408_input_20261209/README.md) over (mathbb Q(i)). Internal metric-unit slots 1 and 6 map to (k,ell); the archive's raw word 6 is twice the internal slot. Transverse word 2 maps to ((e^2+i e^3)/2). The full spin intertwiner is generated by an exact common Clifford vacuum and its five dual operations, with the sign on the ninth transverse direction fixed by the vacuum Cartan action. The nonzero map intertwines all 11 Clifford matrices and is invertible by irreducibility. The exported entire matrix fixes its scalar, with (s_{31}mapsto s_0-i s_1). This is an explicit marked isometry, not an assertion of equality to a separately embedded physical transport map.

The raw unit input (- (w_2wedge w_6)s_{15}/4) therefore maps to a gamma-traceless two-form spinor with field
[
u_{m ref}=(e_{64}+e_{97}+i(-e_{65}+e_{96}))/2.
]
The replay checks all components also via the literal transported contraction, before replacing it by the abstract expected highest read. The ordinary equation comparator in the same normal scale is
[
z_{m ref}=e_{64}+e_{97}+i(-e_{65}+e_{96}).
]
Thus the preexisting real detector, extended linearly, reads (i/2) on this complex class. The normalized complex-linear detector for this particular input is (-2i,ho), not an imaginary-part operation. If using rational or different marked frames, transport both comparator and detector together. This is not an evaluation of a selected 117 candidate cochain.

Replay from repository root, with the same (D) as above:

```sh
H=results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin
G=results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin
E=results/component_susy_euler_polynomial_v1/device.json.bin
cargo run --offline --release --manifest-path "$D/Cargo.toml" --bin witt_join -- "$H" "$G"
cargo run --offline --release --manifest-path "$D/Cargo.toml" --bin gamma_bridge -- "$H" "$E"
```

Outputs match `witt-ordinary-join.json` and `gamma-bridge.json`.
