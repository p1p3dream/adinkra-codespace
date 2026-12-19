# Separating the fifteen- and sixteen-derivative maps

[Gates, Hu and Mak, text below (2.7)](https://inspirehep.net/files/d6454965ffc8546f3ade0c065e511077#page=7) propose fifteen spinorial derivatives for the spinor-vector H(V). [Their scalar scan, (4.35)](https://arxiv.org/pdf/2002.08502#page=37) uses **sixteen** for the 65 graviton projection. These are not interchangeable.

In the linear flat constant-coefficient problem, assign weight 1 to D and 2 to p. In PBW order the candidate symbol space for a target T at weight n has pieces

    Hom_Spin(11)(T, Sym^j(vector) ⊗ Λ^(n−2j)(spinor)), j=0,...,floor(n/2).

All modules are complexified. These are Lorentz possibilities before imposing torsion constraints, geometry, quotient conditions or identifications. The symmetric D anticommutator spans the momentum vector, so the lower exterior degrees cannot be silently discarded for general ordered derivatives.

| Target | Weight | Multiplicities in increasing j | Total |
| --- | ---: | --- | ---: |
| gamma-traceless spinor-vector 320 | 15 | 1,3,6,8,6,3,2,1 | 30 |
| spinor trace 32 | 15 | 2,1,1,3,2,1,1,1 | 12 |
| symmetric traceless 65 | 16 | 1,0,4,1,5,0,2,0,1 | 14 |
| three-form 165 | 16 | 2,3,4,5,6,2,2,1,0 | 25 |
| marker detector 17160 | 6 | 2,2,0,0 | 4 |

Thus the fully antisymmetric 320 map has one leading coefficient up to scale. There are 29 additional Lorentz possibilities for its momentum completion, not 29 established gauge freedoms. For an explicitly antisymmetrized operator only j=0 is used. The marker detector here is an operator on U, not the pure degree-six gauge generator of the other test.

The [free-quotient result](../p05_117_transverse_restriction_20261212/regular/scalar_bridge/README.md) applies to an actual covariant strict image of smaller positive generic rank (with parity shift if needed). An injective map can have free image isomorphic to U even if its fibre loses rank. Nonfreeness is not itself evidence of pure gauge. The generic kernel and the linearized constraints must be tested before inferring the physical meaning of H.
