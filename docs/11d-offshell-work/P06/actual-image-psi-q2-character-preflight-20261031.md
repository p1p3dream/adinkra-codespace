# Second-derivative gravitino family preflight

The complete homogeneous second-derivative Lorentz Hom space in the current scalar-source architecture has **seven** columns. This is a character count, not a construction or Ward result. The source grading `theta degree minus twice momentum degree = 17` puts `q=2` at theta21; its field-to-D reversal sign is `(-1)^(21*20/2)=+1`.

The input representation is `Sym²(V) tensor V tensor S32`, dimension 23,232. Exact B5 Weyl alternation decomposes it as

```
2·00001 + 01001 + 3·10001 + 11001 + 2·20001 + 30001.
```

On pure gauge `psi=p tensor epsilon`, the input restricts to `Sym³(V) tensor S32`, dimension 9,152, decomposing as

```
00001 + 10001 + 20001 + 30001.
```

Hodge duality to the saved theta11 genome gives relevant theta21 multiplicities `00001:1`, `01001:1`, `11001:2`, `30001:2`, with `10001` and `20001` absent. Thus three independent maps can act on gauge inputs: one `00001` and two `30001`. Four maps are gauge-inert: one `00001`, one `01001`, and two `11001`.

The exact character script also reconstructs the q1 decomposition and the dimensions of all input irreducibles as independent controls. A separate audit checked the Weyl alternation, Hodge level, semisimple restriction and all dimension totals. The machine receipt is `actual-image-psi-q2-hom-inventory.json`.

The q≤1 full-320 exclusion does not extend to q2. The one theta21 `00001` highest seed has now been built exactly as `e0 wedge L^10/10!`, with 3,003 terms and five raising checks. Its standalone ambient `Fhat120` image is nonzero on 360 cells, with four matching GPU modes and zero sanitizer errors; see `rank120-psi-q2-theta21-spinor-v1/seal.json`. This seed is not yet normalized as a q2 Clebsch map on the gravitino, and its source membership is untested. The two gauge-active theta21 `30001` highest seeds are now constructed by a targeted 9,536-column raising system: exact rank 9,534 and nullity two, 22,852 integer rows independently verified, with a coefficient mutation detected. See `actual-image-psi-q2-theta21-30001-kernels.json`. Their Clebsch maps on the q2 gravitino domain are not yet constructed, so their Ward and source-constraint effects remain unknown. No q2 Ward solution, transverse rank, physical-null content, or off-shell closure is claimed.

A subsequent bounded q2 test has now evaluated the unique gauge-inert spinor contraction `p² Γ·ψ−Γ(p)(p·ψ)`. Its theta21 L10 source fails both constrained-source branches, and an exact `M_sigma/N_old` minor proves its residual independent of the q1 alternating spinor trace direction. This closes only that two-channel trace repair, not the complete q2 family; see `actual-image-psi-q2-spinor-trace-repair-negative-20261031.md`.

An exact monogenic projector isolates the gauge-active `30001` summand of `Sym³(V) tensor S32`. Applied to the pure-gauge cubic it is nonzero for `p²≠0`, with a simple `(8/13)(p²)^3` evaluation canary. The two exact theta21 `30001` highest seeds are available; the missing step is their normalized Clebsch evaluation on the projected gauge input. See `actual-image-psi-q2-30001-monogenic-projector-20261031.md`.
