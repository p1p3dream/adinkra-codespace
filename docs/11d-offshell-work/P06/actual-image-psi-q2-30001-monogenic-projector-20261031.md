# Exact abstract q2 gauge-active 30001 projector

The two theta21 `30001` copies in the q2 Hom inventory can be fed by a complete abstract projector from `Sym³(V) tensor S32`. This is a representation-level construction and a normalization aid, not yet a theta21 source-constraint or curvature result.

Represent a symmetric rank-three vector-spinor as a homogeneous degree-three spinor polynomial `h(x)`. Write `X=Gamma(x)`, `D=Gamma^a partial/partial x^a`, with Clifford convention `Gamma(p)^2=p²`. The anticommutator is `{D,X}=2E+11`, where `E` measures polynomial degree. The `30001` summand is the monogenic kernel `D h=0`. Its projector on degree-three polynomials is

```
P_30001 h = h -(1/15) X D h -(1/30) X² D² h +(1/390) X³ D³ h.
```

Indeed, `D X D h=15 D h-X D² h`, `D X² D² h=2 X D² h+X² D³ h`, and `D X³ D³ h=13 X² D³ h`, so the four terms have zero Dirac derivative. The formula fixes every already monogenic `h`, hence is idempotent. `Sym³(V) tensor S32` has dimension 9,152 and the Dirac target `Sym²(V) tensor S32` has dimension 2,112, leaving the expected irreducible `30001` dimension 7,040.

On the pure-gauge abstract input `h(x)=(p·x)^3 epsilon`, the output is

```
(p·x)^3 epsilon
 -(1/5) X (p·x)^2 Gamma(p) epsilon
 -(1/5) p² x² (p·x) epsilon
 +(1/65) p² x² X Gamma(p) epsilon.
```

At `x=p` this equals `(8/13)(p²)^3 epsilon`, which is nonzero on the nonnull locus. Thus each theta21 `30001` embedding can genuinely contribute to the q2 gauge Ward system. The two exact theta21 highest seeds are in `level21_30001_highest_weight_kernel_{1,2}.i16le` and bound by `actual-image-psi-q2-theta21-30001-kernels.json`.

The next gate is an exact Clebsch evaluation of this projected pure-gauge input at `p=z`, then a two-copy `M_sigma/N_old/Fhat120` screen. A nonzero abstract projector does not establish source membership, gauge descent, transverse rank, or an off-shell formulation.
