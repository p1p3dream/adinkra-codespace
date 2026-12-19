# One extra ideal equation class at radical count five

**Result.** At the pinned nonzero null momentum, the Cartan ring \(B\) has a one-dimensional \(H^3\) and zero \(H^4\) in the Spin(9)-invariant multiplicity of the active Clifford simple at radical count five. The two differential ranks over \(\mathbb Q\) are **15 and 6** on the \(22\to22\to6\) cochain panel. This is a different sector from the [count-three calculation](p05_full32_cartan_boundary_minor-20261203.md); it does not add a ghost-three physical wave to the gravitational complex.

## Why one evaluation is sufficient here

Use the actual Cartan orbit point \(e_0+e_{24}\) with both radical and active parts nonzero, as certified in the count-three calculation. The \(36\) compact infinitesimal generators, together with independent active and radical scalings, have tangent rank \(16\) at this point. The full irreducible Cartan cone has dimension \(16\): its projective base is the five-plane orthogonal Grassmannian in eleven dimensions, of dimension \(15\). The separate scalings preserve its homogeneous ideal by total degree and boost. Thus the orbit of the evaluation point under the compact complexification and the two scalings is dense. A homogeneous equivariant cochain vanishing at that point vanishes on the whole cone. This is not an assertion that evaluation is injective on arbitrary non-equivariant cochains.

For each bidegree \((a,r)\), retain the output weight \(a w(e_{24})+r w(e_0)\). Impose the infinitesimal stabilizer equations on the value, using the induced Clifford spin action and the exterior action on radical words. Include the scalar \(a s_{\rm act}+r s_{\rm rad}\) for generators of the stabilizer involving rescalings. For bidegrees on an axis, use the stabilizer of the corresponding single spinor instead; the evaluation of a one-input cochain is unchanged by deleting its unused spinor. No other orbit coverage is needed.

| Ghost | Radical lambda degree | Weight space dimensions | Stabilizer nullities |
|---|---|---|---|
| 2 | \(0,1,2\) | \(1720,1073,252\) | \(7,11,4\) |
| 3 | \(0,1,2,3\) | \(308,258,73,4\) | \(5,10,6,1\) |

The nullities match the independent Weyl counts of global compact cochains in every bidegree. Those counts use the [boost-refined Cartan character](p05_full32_cartan_compact_panel-20261203.md) with the exterior factor of degree \(5-r\) in place of \(3-r\); the ghost-four counts are \(1,3,2,0,0\). Since global evaluation is injective and its image lies in the stabilizer kernel, dimension equality identifies the image with that kernel. The modular pivots at \(65521\) are used only to construct rational candidates. Every rational kernel vector is verified against the literal stabilizer equations with independent normalized free entries. The differential ranks are computed over \(\mathbb Q\), not inferred from one prime.

## Ranks and connecting class

Apply the full fixed-null operator at the same point, including both active Clifford and radical exterior terms. The differential squares to zero on all \(44\) tested inputs. The degree-two and degree-three ranks are \(15\) and \(6\), with respective nonzero minors \(-8589934592\) and \(-60\). The kernel at ghost three has dimension \(16\). The receipt records a rational closed column not in the incoming span: adjoining it raises the rank from \(15\) to \(16\), with a nonzero minor \(-94489280512\). Thus the one-dimensional Cartan \(H^3\) is certified by both ranks and an explicit evaluation-basis class; \(H^4(B)=0\) in this sector.

Let \(I=\ker(A\to B)\), where \(A\) is the gravitational ring. The ordinary gravitational \(H^3\) is supported at radical count three, so \(H^3(A)_5=0\) in the compact multiplicity. The long exact sequence in count five therefore includes
\[
 0\longrightarrow H^3(B)_5
   \longrightarrow H^4(I)_5
   \longrightarrow H^4(A)_5
   \longrightarrow 0.
\]
The extra Cartan class gives exactly one independent ideal equation multiplicity in the kernel of the comparison to the gravitational equations. This is not a claim of a new propagating mode, a descended kinetic, or a splitting respecting the full supercharges.

Replay from the repository root with the [checker](../../../scripts/offshell11/p05_full32_cartan_count5_cohomology.py). The [receipt](p05_full32_cartan_count5_cohomology-20261203.json) includes all three selected minors and the cycle coordinates.
