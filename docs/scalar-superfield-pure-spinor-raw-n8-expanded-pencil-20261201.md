# Actual projected products and the expanded \(11+2\) common-input pencil

1 December 2026. The \(m=3\) and \(m=4\) slots only. The new product columns are computed exactly. The expanded pencil below uses necessary closure rows; it does not certify a non-exact physical class.

## Exact action of the three added symbols

Write \(Z_9,Z_{10},Z_{11}\) for the three [projected symbols](scalar-superfield-pure-spinor-raw-n8-m3-casimir-complement-20261201.md), in their certified order. An exterior spectral projector can be transferred through each covariant graph map to the coupled \(H^3V\otimes P_3^\vee\) probe. The exterior irreps selected here each have one matching coupled-input copy, in the low cubic factor. The repeated exterior copy at eigenvalue 215 affects the image, but not uniqueness on the input. Both exterior copies are retained when normalizing the projected graph at the highest vector.

The exact evaluator constructs the two primitive integral highest inputs and couples them to the existing exterior highest spaces. The normalized highest output matrix for \(Z_9\) is \((384000)\); for \(Z_{10},Z_{11}\), in the output highest basis recorded by the checker, it is
\[
 \begin{pmatrix}0&-17408/9\\51200/3&-833536/9\end{pmatrix}.
\]
The checker recovers the earlier channel rows at both audit primes after undoing the primitive highest-input scale. This binds both the signed Chevalley vector phase in the momentum slots and the cubic dual variance. The actual probes use the quadratic-annihilator dual \(P_3^\vee\), with no ambient-ideal replacement.

At each requested point, transfer its polarized input weight to the dominant chamber, project by a compact contravariant Gram system, and undo the Weyl word on the exterior output. The spin labels have unit norm and the zero-weight vector has norm 2 in the normalized Chevalley basis; the root adjoint and inverse Weyl identities are checked. Only needed lowering weights are built. The six products with \(u_{44},u_{84}\) use seven exact Gram blocks, of maximum width 24, with 57 cached weight bases counting lowerings. This avoids applying a dense exterior Casimir polynomial. No hypothesis that the factor projections preserve \(d_2\)-exactness of the old graphs is used.

The [actual product receipt](scalar-superfield-pure-spinor-raw-n8-m3-projected-products-20261201.json) carries both \(d_R\) and \(d_A\) for all three shared rows and all sixteen archived closure probes. The exact \(m=4\) changes annihilate the shared rows. The CPU computation took about 6.4 seconds; the [pencil receipt](scalar-superfield-pure-spinor-raw-n8-expanded-pencil-20261201.json) is exact rational arithmetic on these entries.

## The necessary common-input strata changed

Graphs 1, 4 and 5 with their **unprojected** completions remain the three proved exact directions and are quotiented out. Write the input as \(a u_{44}+b u_{84}\), with \(t=a/b\) on the affine chart \(b\ne0\). Restore the same input on the carried \(m=4\) products by requiring \(c=(b s_{672},a s_{128},b s_{128})\). Thus the affine compatibility is \(c_2-tc_3=0\); the true infinity constraints are both \(c_1=c_3=0\).

The sixteen rows on all corrected products have exact rank six. Using six independent rows and the affine compatibility gives a \(7\times8\) pencil in graph indices \(2,3,6,7,8,9,10,11\). The primitive gcd of all eight maximal minors is
\[
 t(13t-4)^3
 \bigl(56293731t^4-147231955t^3+20936734t^2-95331808t+19340640\bigr).
\]
The quartic is irreducible over \(\mathbb Q\), with four distinct complex roots, two real. Its root ranks were checked over the degree-four field, not inferred from a generic numerical sample.

| Input ratio | Necessary rank on eight remaining coefficients | Necessary kernel dimension |
|---|---:|---:|
| Generic affine | 7 | 1 |
| \(a=0\) | 6 | 2 |
| \(a:b=4:13\) | 4 | 4 |
| Each root of the quartic | 6 | 2 |
| \(b=0\) with both endpoint constraints | 8 | 0 |

In particular the old \(4:13\) restriction does **not** carry over. The primitive generic direction is
\[
 G=1680X_2+51X_3+676Z_9+1260Z_{10}.
\]
With \(b=1\), its true single-operator \(m=4\) coefficients are \((-10321920(13t-3),-107520)\). The kernels on the exceptional strata and the exact infinity minor are in the receipt. These are coefficient kernels of the actual tested pencil, not full closure kernels.

## Exactly zero at \(4:13\), a nonzero field elsewhere

At \(4:13\) the four directions are \(X_2,X_3,Z_9,Z_{10}\) with \(m=4\) completions \((-6144,256),(0,-5120),(0,0),(0,-1536/7)\). The prior [exact scalar factor witness](scalar-superfield-pure-spinor-raw-n8-single-input-veto-20261201.md) gives \(B(0)(4u_{44}+13u_{84})=0\).

The two new directions at this ratio both project \(X_1\), which, like \(X_2,X_3\), has an isolated scalar \(DD\) factor. Wedge by \(B\) is a \(\operatorname{Spin}(11)\) intertwiner. The exterior factor Casimir therefore moves through that wedge map, and the cubic factor commutes with it. Both projected symbols retain a right \(B\)-factor at top Weyl degree. As in the older zero-output argument, full Clifford multiplication produces the \(m=4\) single contraction and a possible \(m=5,D^3\) double contraction that vanishes at null by the boost bound. Pivot uniqueness identifies the resulting \(m=4\) output with the displayed correction. All four completed outputs at \(4:13\) are consequently identically zero modulo the old proved exact directions. This is not an assumption that either projected operator is itself \(d_2\)-exact.

At the generic ratio the output is **not identically zero**. At \(a:b=1:1\), a certified pure point \(\lambda_A=A_{15}\), \(\lambda_R=R_9+R_{14}\), the active dual \(128\) highest row and the designated exterior-fourteen mask give coefficient \(-46448640\) in \(b=1\). There is no \(m=4\) contribution to this coordinate. Because \(M_{672}u_{44}=0\), the completed generic field is affine-linear in \(t\) and exactly zero at \(4/13\). It is thus \((13t-4)/9\) times the field just tested at \(1:1\). Only one full closure and non-exactness test is needed for that entire generic line.

## Remaining decisive tests

The generic line and the extra directions at \(a=0\) and the quartic roots have not passed **full** \(d_3\) or the comparison modulo the actual \(\operatorname{im}d_2\). Six measured closure rows are still below the conditional post-pivot upper bound ten. A separating assembly in the invariant \(b=0,1,2\) degree-four panel (dimensions \(7,11,6\)) or direct exact verification of the surviving field tensors is needed; the raw parity panel before invariants has 480,225,536 components. For a closed survivor one still needs the actual rank-12 exact image in the same degree-three coordinates, or a verified detector. Raw nonzero does not establish either closure or non-exactness.

The [projected-product replay](../scripts/offshell11/evaluate_quartic_pure_spinor_raw_n8_m3_projected_products.py) and [pencil replay](../scripts/offshell11/seal_quartic_pure_spinor_raw_n8_expanded_pencil.py) are byte-identical. No lower slot, dense job, GPU job, or physical witness is claimed.
