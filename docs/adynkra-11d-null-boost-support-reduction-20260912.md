# Null-boost support reduction for the scalar comparison

September 12, 2026. This argument concerns the fixed homogeneous
Lorentz-covariant polynomial comparison class, not arbitrary parents.

## 1. Source grading at a fixed nonzero null momentum

Use the pinned Clifford basis with N=Gamma0+Gamma1 and
H=Gamma0 Gamma1 / 2. Direct Clifford multiplication gives [H,N]=N.
The radical E=im N=ker N has H-weight +1/2 and dimension sixteen.
The complementary sixteen-dimensional eigenspace has weight -1/2.
The device checks these eigenvalues against all 32 coordinate columns
and the independently recorded radical basis.

In the equivariant PBW exterior model Lambda^k S, the subspace with
exactly r radical factors has weight r-k/2. The constrained fibre is
J squared, hence the direct sum of r>=2 sectors. Its J cubed part has
r>=3. These are fibre statements at this null momentum; a global
splitting of these spaces is not assumed.

## 2. Covariance supplies a finite support theorem

Suppose F(p):Lambda^k S -> T is Lorentz equivariant and homogeneous
of momentum degree q. For a boost g(t) with g(t)p=t p,

```
T(g(t)) F(p) S(g(t))^-1 = F(t p) = t^q F(p).
```

Consequently an input of weight r-k/2 can only map to output weight
r-k/2+q. This uses the active representation action consistently on
source, momentum, and target, not a mixture of active and passive
frame conventions.

The maximal boost weights of the curvature targets are 2 for Weyl,
1 for a four-form, and 3/2 for a two-form spinor. The four-form has at
most one positive null index. The two-form spinor adds spinor weight
1/2 to the two-form maximum 1; its gamma-traceless subrepresentation
cannot increase that bound. The Weyl maximum 2 follows from its two
antisymmetric index pairs. Its maximal-weight space is a symmetric
traceless transverse 9-by-9 matrix, dimension 44. These standard Weyl
boost weights and trace relations are also written explicitly in
[Coley, Milson, Pravda and Pravdova, equations (4)-(9)](https://arxiv.org/html/gr-qc/0401008v2).

For the fixed scalar comparison, with d derivative indices, the
homogeneous momentum degrees and maximal target weights are

| Curvature | q | Maximum target weight |
|---|---|---|
| Weyl, k even | k/2+d | 2+d |
| Four-form, k even | k/2-1+d | 1+d |
| Fermion, k odd | (k-1)/2+d | 3/2+d |

Thus every such operator vanishes on r>=3. On r=2 its output has
maximal possible target weight. In the Weyl case this is exactly
p tensor ... tensor p times the 44-dimensional top Weyl space.
The same conclusion holds before symmetrizing the d derivative
indices: the only way to attain weight d is for every vector factor
to have weight +1. Their traces therefore vanish automatically there.

The physical comparison vanishes on J cubed by its construction.
It follows that equality on every r=2 source and on the 44 determining
Weyl coordinates proves equality on the entire constrained fibre.
At our Cartesian null momentum p=(1,1,0,...,0), take the coordinates
R_(0i|0j) for 2<=i<j<=10, plus R_(0i|0i) for 2<=i<=9.
The missing ninth diagonal follows from the transverse trace relation.
Taking every derivative index equal to 0 determines the p^d factor.

The two sides are covariant, and the nonzero complex null cone is one
Spin orbit. Fibre equality therefore extends to the punctured null
cone. This does not assert a new equality of unsaturated modules at
the origin, nor permit division by momentum in the ambient operator.

## 3. Size of the resulting check

The necessary source count at exterior degree k is

```
choose(16,2) choose(16,k-2).
```

At k=8 it is 960,960. At any k its maximum is 1,544,400.
This is a completeness reduction, not random sampling.

For conservative source-action lookup the theta-24 implementation
also caches r=0 and r=1, for a total of 1,156,870 source states.
If an intermediate source has r>=3, an undressed Wi vanishes by the
same weight theorem. The cached composite W0 E0 also vanishes on that
sector: E0 is a component of a covariant vector-valued degree-one
source operation, so W0 E has target maximum weight three and source
weight shift five. No assumption that each individual summand of a
source derivation preserves the constraint is required.

## 4. Independent regressions and limits

A scan of the sealed theta-25 ambient cache checks all six operators,
five candidates and the physical target, on every r>=3 source. All
891,702,240 stored coefficients vanish. This regression fixes the
implemented boost sign and input convention; it is not a substitute
for the covariance argument above.

The frozen theta-24 formula also passes an independent 512-source
check before the derivative Cartan projections, with zero residuals.
That check helps distinguish an actual raw-tensor identity from an
identity created only after projection. The final full reduced-sector
certificate supplies the exhaustive check.

This lemma does not prove the existence of a coefficient combination
at another level. Each proposed combination still needs its own exact
identity, source-action verification, and arithmetic certificate.
