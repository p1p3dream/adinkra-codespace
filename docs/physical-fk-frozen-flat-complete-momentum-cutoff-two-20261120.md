# Complete strict-flat three-form target through momentum degree two

20 November 2026. On the reduced polynomial null shell, the entire strict-flat three-form target of momentum degree at most two has dimension **345,488**. This now includes arbitrary mixtures of momentum degrees and exterior PBW grades at the stated cutoff. Every solution is actually homogeneous quadratic. The unchanged frozen source realizes all of these solutions with zero ordinary quotient metric, using the existing full-band exact lifts.

## The lowest momentum equation acts on one exterior slot

Write \(A=A_0+A_1+A_2\) by momentum degree. Ordinary exterior closure excludes the constant term, and puts the linear term in the form \(A_1=p\wedge B\) with constant two-form donor \(B\). At the lowest momentum power in the literal Rarita curl, only the wedge part of the Weyl derivative on \(A_1\) contributes. Its contraction inserts another momentum; the derivative of \(A_2\) also contributes only to higher powers. There is no cancellation across those powers on the homogeneous polynomial null quadric.

In PBW degree \(32-h\), volume duality identifies \(B\) with a tensor in \(\Lambda^2 V\otimes\Lambda^h S\), where \(S\) is the hole spinor space. Exterior multiplication by a Weyl derivative selects one hole by alternating contraction. The ordinary form wedge, Clifford trace and map to the Rarita curl act on the selected spinor slot and the external vector-form labels, and do not act on the remaining holes. Thus, up to the common volume sign, the lowest-power condition is \(L_h B=0\), where
\[
L_h=(R_{\mathrm{lead}}\otimes 1)\iota_{\mathrm{alt},h}
\]
for one fixed polynomial map \(R_{\mathrm{lead}}\) on a two-form and one spinor.

As in the [quadratic projected-trace prolongation](physical-fk-frozen-flat27-quadratic-target-20261120.md#exterior-contraction-gives-the-lower-pure-grades), exterior contraction on any spectator anticommutes with selecting a slot. This takes \(\ker L_h\) into \(\ker L_{h-1}\). For any nonzero exterior tensor with \(h\ge2\), choose \(h-2\) indices from a nonzero basis coefficient and contract along them; the resulting degree-two tensor has a nonzero coefficient. Consequently \(\ker L_2=0\) implies \(\ker L_h=0\) for **every \(h\ge2\)**, without enumerating the larger exterior spaces.

## Exact two-hole certificate

The constant two-hole donor is \(\Lambda^2 V\otimes\Lambda^2 S\), of dimension **27,280**. Its complete character calculation gives 11 distinct dominant weights and 13 highest-copy columns. All simple-root highest spaces are solved exactly. Then, at the complex null evaluation \(p=e^7+i e^8\), each lowest-power Rarita matrix has full column rank. In the two repeated-irrep sectors, the literal \(2\times 2\) minors have determinants \(154{,}618{,}822{,}656\) and \(-96{,}636{,}764{,}160\). The other nine sectors have nonzero literal entries. A second exact replay at real null momentum \(p=e^0+e^7\) attains every one of the same ranks on different literal rows. The output contraction is over exact Gaussian integers.

A global kernel would be a Lorentz subrepresentation and contain a nonzero highest vector. It would have to vanish at this one mandatory evaluation. The full-column minors exclude every such vector. No sufficiency claim about a generic sample is needed for the exclusion. The resulting \(\ker L_2=0\), combined with the spectator contraction identity, excludes every linear term of exterior PBW degree at most 30. In fact, this part of the exclusion is necessary for arbitrary higher momentum orders as well, because it uses only the lowest-power equation.

## What remains at the top and why it closes the cutoff

At exterior PBW degrees 31 and 32 the lowest-power equation alone is weaker. The exact coupled tests [at weight 33](physical-fk-frozen-flat-mixed-weight33-20261120.md) and [at weight 34](physical-fk-frozen-flat-mixed-weight34-20261120.md) exclude the possible linear terms there. Those proofs use the degree-two cutoff when removing the longitudinal quadratic contribution. Higher momentum orders are therefore not claimed closed.

No constant or linear part remains. The [homogeneous quadratic calculation](physical-fk-frozen-flat-homogeneous-quadratic-20261120.md) then supplies the complete target and image, with nonzero directions only at exterior PBW degrees 28 through 32:

| Exterior PBW degree | Dimension |
|---:|---:|
| 28 | 182,182 |
| 29 | 128,128 |
| 30 | 31,461 |
| 31 | 3,552 |
| 32 | 165 |
| **Total** | **345,488** |

## Sharp momentum threshold on every normal thickening

The independent [normal elementary-divisor theorem](physical-fk-frozen-strict-normal-elementary-divisors-20261119.md#exact-smith-counts-and-all-normal-thickenings) identifies the strict kernel modulo \(q^n\), \(q=p^2\), with \(q^{n-1}\ker L_q\) in its last normal layer. Multiplication by \(q^{n-1}\) raises homogeneous central momentum degree by exactly \(2(n-1)\). Because the quotient ideal and the factors are homogeneous, the identification respects the corresponding degree filtration with that shift; an inhomogeneous representative of smaller degree cannot contribute to the last layer.

It follows that **the first nonzero momentum degree is \(2n\)** on \(q^n=0\). The entire target through that first nonzero degree has dimension **345,488**, all in that one degree. Multiplying the verified frozen source lifts by \(q^{n-1}\) gives the entire image there, again with zero ordinary quotient metric. In particular, there are no nonzero strict-flat three-form potentials of momentum degree at most two on any \(n\ge2\) normal thickening. None of the reduced-shell directions persists as a nonzero reduction on the first thickening.

[Exact joint certificate and all preceding literal receipts](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat-homogeneous-quadratic-20261120/). This settles the whole reduced-shell strict-flat three-form target and its frozen image at this momentum cutoff. It does not construct a regular independent off-shell \(K\) or decide the full off-shell physical equation complex.
