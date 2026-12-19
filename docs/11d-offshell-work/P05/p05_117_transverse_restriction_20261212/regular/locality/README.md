# A locality test for the 11D wave: the shortest free complex

**Result at the linearized level.** To model the ordinary nonzero-null wave of the selected 117 by a finite free polynomial complex in all eleven momenta, with no other cohomology away from the vertex, the shortest possible interval has **seven arrows**, not one. At this width the minimal numbers of component slots are forced:

| BV coordinate ghost number | 3 | 2 | 1 | 0 | −1 | −2 | −3 | −4 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Minimal rank | 1 | 11 | 98 | 583 | 583 | 98 | 11 | 1 |

The ordinary polynomial gauge and equation complex attains this. A field-to-equation matrix alone cannot, even with arbitrary finite rank. The theorem does not assume a strict supersymmetry action or rotation-equivariant comparison maps.

**What this compares.** This is the content of [Cederwall, Table 1 and §3.1](https://arxiv.org/pdf/0912.1814#page=21) for the zero modes of the scalar pure-spinor field Ψ. In order, the first four slots are scalar, vector, vector plus two-form plus spinor, then symmetric two-tensor plus three-form plus vector-spinor. The other four are dual. This matches the free component content, not an identification of nonlinear actions. Cederwall's [manifestly supersymmetric BV action](https://arxiv.org/abs/1001.0112) has additional pure-spinor variables; calling the entire formulation merely on-shell would miss that distinction. The unconstrained scalar superfield in [Gates, Hu and Mak](https://arxiv.org/abs/2002.08502) is a different object.

## Exact scope

Let A be the 11-variable momentum polynomial ring in characteristic zero, or its localization at the vertex. Write U for its punctured spectrum and i for the reduced nonzero-null divisor in U. Let M=i_*W*, where W* denotes the **punctured wave bundle**, not a dual. We require the complex on U to have just this one cohomology sheaf, placed in degree zero. For an obstruction it suffices to require this on the punctured local spectrum at the vertex. This is not a demand that every pointwise evaluated complex have cohomology only in degree zero: restricting to the divisor creates an adjacent kernel as well.

We use the [selected punctured comparison](../../../p05_full32_standalone_117_punctured_null_review-20261208.md) and [ordinary section identification](../../../p05_117_reflexive_wave_vertex_20261208.md). The matched two-term symbol there is generically injective, has simple normal factors and gives M. These terms are bundles on the puncture, not known free over the vertex. We do **not** assume the transverse 65,536 quotient already glues over the puncture. The test applies to any proposed globalization that preserves this wave sheaf. Matching just the number 256 on a single ray would be insufficient.

## Existence and normalization

Let B be the [ordinary free component complex](../../../p05_117_origin_ordinary_comparator_20261209/README.md) shifted so the field is at −1 and the equation at 0. Its seven maps are

    s, r, K, E, K^T, r^T, s^T

in degrees −4 through 3. On each chart with one momentum component a unit, the two exterior gauge stages split by contraction with a vector evaluating to one on p. The gradient and symmetric gradient are split injective there and the three-form gauge has precisely the preceding exterior kernel. The coefficient transposes give the dual cancellations. What remains is a square symbol of size 583−88=495. Away from the quadric it is invertible: on transverse representatives the bosonic operators reduce to p² times units including the invertible trace adjustment. In the spinor sector the transverse gamma trace of the Rarita-Schwinger equation kills the gamma trace of the field since the momentum slash is invertible; the remaining equation kills the gamma-traceless part. Hence there is no sheaf kernel. On the punctured quadric the archived ordinary first-normal identification gives 256 simple factors, with cokernel W*. This uses the same ordinary comparison hypothesis as the selected calculation. The [coefficient conventions](../../../../../adynkra-11d-linear-equation-bridge-20260912.md) and ordinary +2 versus raw −4 comparison are unchanged.

## Why seven arrows are necessary

For the puncture of a regular 11-dimensional affine space or its vertex local ring, cohomology of a free term can occur only in degrees 0 and 10 (the regular sequence of eleven coordinates). For a free complex F in degrees [−a,b], the hypercohomology of its restriction can therefore occur only in

    [−a,b] union [10−a,10+b].

This is a necessary support test, not a degeneration assertion. We need b ≥ 0, a ≥ 1 since M is nonzero torsion and cannot embed in a free term. The [archived Bott calculation](../../../p05_117_origin_basechange_20261209/tor-inclusion.md) gives nonzero cohomology of M on U in degrees 1, 3 and 6. Indeed the punctured cone is a multiplicative-line torsor over the projective quadric, so its pushforward includes all twists. These intermediate groups are supported at the vertex as modules and survive localization there. The wave is self-dual as an ungraded bundle: the transverse types 44, 84, 128 are self-dual and null rotations act trivially. The divisor is principal with trivial normal line. Thus the derived dual of M has its dual wave in **sheaf degree 1**. Apply the same support test to the dual complex in [−b,a], now requiring degrees 2, 4, 7. For a+b ≤ 7 the only possible interval is [−4,3]. [Exact check](window.log).

## Why the minimal slots are forced

For two finite free complexes P and Q the least possible internal Hom degree is l = min(Q) − max(P). Local cohomology of that Hom complex at zero vanishes below l+11 by the same regular sequence. When l ≥ −9 both degree-zero and degree-one local cohomology vanish. The localization triangle thus identifies chain maps modulo homotopy on the affine base with morphisms in the derived category on U. This argument concerns **derived** restriction, not literal gluing of local homotopies.

For F and B both in [−4,3], l ≥ −7 in either direction and for endomorphisms. Their isomorphism on U through M lifts in both directions; the inverse identities lift modulo homotopy. This gives a chain homotopy equivalence over A. At zero all maps of B vanish. After cancellation of unit pairs over the vertex local ring, the same is true of a minimal F. A homotopy equivalence of these minimal complexes reduces to an isomorphism in every degree. This proves the table, not merely a match of Euler characteristics. On the polynomial ring the conclusion concerns the specialized cohomology and local minimal ranks, not a particular global basis. See the [second proof](AUDIT.md) without the Bott calculation.

## What is local, and what remains open

* A comparison of the two-term selected object with B **on the puncture** exists in the derived category. It does not extend as an equivalence of the particular coherent two-term prolongation through zero: that prolongation has only C in degree zero, whereas B has, for example, A/(p) in degree 3 from the last divergence. The [matched defect](../../../p05_117_vertex_exact_thresholds_20261209/README.md) of length 329273 and ordinary origin field dimension 583 are different invariants. No selected raw origin spectrum is assigned.
* For the full polynomial B, every algebraic endomorphism of M on the puncture lifts to a polynomial chain map unique **modulo homotopy**, by the same Hom argument. Thus the physical charge action on M lifts with its algebra relations modulo polynomial chain homotopies. Use the suspended signs for odd maps. This is an existence result, not a new table of operators. There is also an [archived explicit polynomial curved lift](../../../../../adynkra-11d-component-curved-lift-proof-20260912.md) for the ordinary component model. No equality of particular representatives, cyclic comparison, or locality of a given quotient section follows.
* Strict closure on the minimal terms is impossible if all 32 charges act **degree by degree** with the nondegenerate translation form at generic momentum. Over a splitting field each nonzero term must have dimension a multiple of 2¹⁶, since the Clifford algebra is Mat₆₅₅₃₆. None does. Adding contractible terms can change this test; cancelling them need not preserve strict closure. Closure on fields modulo gauge without equations is also a different requirement. The [fixed-null nonsplitting test](../special/README.md) addresses the particular projections, not all completions.

This is a finite polynomial, linear, free-complex locality test. It does not decide the strict 2³² problem, nor does it establish a global supersymmetric action.
