# A finite compiler for the divided frozen curvature comparison

20 November 2026. The [vanishing orthogonal-pair residual](physical-fk-frozen-pair-residual-boost-order-20261120.md) can be replaced by an exact comparison at **one complementary null pair**. A finite nilpotent power is the necessary and sufficient regularity condition on the source value at that pair. Three literal source bands matched their exact covariant counts, including both quadratic upper bands. The corresponding divided output envelope has just **121 Einstein** and **314 Rarita** Spin(9) coordinates before imposing the source image and coupled equations. These counts do not decide the quadratic lift.

## Polynomial sources from one value and one nilpotent power

Fix null covectors \(p,n\) with \(p\cdot n=1\). Let \(u_0\) be a nonzero null vector orthogonal to both. A null rotation generator \(N\) fixing \(p\) satisfies \(Nn=u_0\), \(Nu_0=0\), so
\[
                 u(t)=u_0+tn=\exp(N/t)(tn),\qquad p\cdot u(t)=t .
\]
The independent Cartan replay checks exactly this root on the two null vectors, along with the four simple Spin(9) roots. In rank tests a nonzero constant scaling of \(N\) is harmless.

At fixed PBW degree \(r\), a polynomial source of multiplier degree \(j\) gives a value \(v\) at \((p,n)\) invariant under the common Spin(9). In the ordinary dual coefficient module \(B_s=\mathcal M_s(d_s)\), let \(\ell\) be its momentum degree and let \(d_s=3,4\) in the Rarita and Einstein sectors. After stripping the common \(p\) twist in the coefficient fibre, the required doubled boost weight is \(2\ell+d_s-2j\). This is \(29-r\) in a frame matter packet and \(30-r\) in a scale matter packet, regardless of which exponent is tested.

Conversely such a homogeneous invariant value determines a unique equivariant section on \(p\cdot u\ne0\), since pairs of a prescribed nonzero pairing form a single orbit. On the transverse normal line its value is
\[
                       t^j \exp(\rho(N)/t)v .
\]
It extends regularly across the generic orthogonal divisor exactly when \(\rho(N)^{j+1}v=0\). Indeed any leading pole has an equivariant nonzero coefficient on the single orbit of independent orthogonal pairs and would therefore occur on this line. Conversely this power condition eliminates every negative power of \(t\). The product null cone is normal and the ordinary dual coefficient module pulled back from the \(p\) cone has the codimension-two extension property: at the apices use its reflexivity and the other cone's depth, and away from the apices it is locally free. Extension over the remaining omitted locus thus produces a polynomial covariant with the original bidegrees. This is not a fit to a single numerical point. Its necessity and sufficiency are what make the complementary-pair compiler a replacement for exporting the global Clebsch arrays.

The literal compiler imposes the four Spin(9) positive roots at zero transverse weight, together with this nilpotent power, on the pinned frame and physical coefficient fibre. The following upper-band controls match independently known characteristic-zero dimensions at both primes 257 and 509:

| Sector, multiplier exponent, input PBW degree | Cartan columns | Polynomial dimension |
|---|---:|---:|
| Einstein, 3, 31 | 1,664 | 1 |
| Einstein, 2, 29 | 197,376 | 15 |
| Rarita, 2, 30 | 72,832 | 18 |

The quadratic bands have nonzero single-coordinate images under the extension power, so simply dropping that power would not implement the polynomial test. The [Einstein degree-31 cubic control](../results/fk_eq40_20261031/physical-fk-frozen-universal-orthogonal-pair-20261120/Einstein-opposite-g31-fourform/receipt.json) also gives actual literal four-form rank one at both primes on 376 selected coefficient rows. All those rows have PBW degree 30. This is a nonzero check of the divided (a=1) experiment, not a result for the untouched lower bands or for the joint comparison.

## Exact top cross-metric cuts in both quadratic tests

The ordinary metric uses one charge on the frame and none on scale. Only \(H_{29}\) in the Einstein matter packet can contribute to its degree-30 cross-metric rows, and only \(H_{30}\) in the Rarita matter packet can contribute to degree 31. The covariant inventory has no scale bands at these output degrees. No smaller input band, or the separate packet at the other weighted metric degree, can cancel these rows.

The literal metric map has rank **2** on each top band at both primes. The Spin(9) row envelope has dimension exactly two at the corresponding grade, establishing characteristic-zero equality. Thus the top-band spaces fall from 15 to **13** for Einstein and from 18 to **16** for Rarita. The whole quadratic matter search loses two directions per sector, leaving 928 and 2,661, respectively, before the other constraints. Selected literal four-form rows have ranks 4 and 7 on these metric-zero kernels at both primes; these are limited four-form checks, not the full rank of the remaining comparison. [Top metric gate and paired controls](../results/fk_eq40_20261031/physical-fk-frozen-universal-orthogonal-pair-20261120/opposite-quadratic-top-metric-gate.json).

## Compact source and target layouts

The frame boost spaces have doubled weights \(-3,-1,1,3\), dimensions \(16,144,144,16\), and transverse characters respectively spinor, vector-spinor, vector-spinor, spinor. The target input weight condition means the plus-spin exterior factor of a frame has exactly **zero to three holes**, and the scalar factor exactly one. The [Spin(9) source inventory](../results/fk_eq40_20261031/physical-fk-frozen-universal-orthogonal-pair-20261120/opposite-source-envelope.json) gives the intertwiner dimensions and the required rank of the nilpotent extension gate in this smaller layout. It removes the need to allocate all raw Cartan source columns when compiling the lower PBW bands.

In all cubic matter bands the Spin(9) intertwiner count already equals the independent polynomial covariant count. Thus \(N^4\) imposes no further condition on those intertwiner spaces. In the quadratic bands it is sufficient to impose \(N^3\) on this smaller space, not on the hundreds of thousands of raw Cartesian labels.

After dividing the forced powers of \(a\), the matter output has the maximal available boost. Its four-form is \(p\wedge\Lambda^3 V_9\); its Rarita curl is \(p\wedge(V_9\otimes\Sigma_+)\), before the Clifford trace equation. Both have all 16 plus spinors in their PBW exterior word. The divided metric is represented modulo gradients by two possible blocks. It has either a transverse symmetric tensor and one missing plus spinor, or one dual-null metric leg and all 16 plus spinors. A two-dual-null-leg term cannot reach the required boost. The [literal little-group character count](../results/fk_eq40_20261031/physical-fk-frozen-universal-orthogonal-pair-20261120/divided-target-envelope.json) gives:

| Coefficient sector | Four-form | Rarita curl | Metric: one plus hole | Metric: one dual-null leg | Total |
|---|---:|---:|---:|---:|---:|
| Einstein | 17 | 36 | 62 | 6 | **121** |
| Rarita | 42 | 96 | 156 | 20 | **314** |

For any Spin(9)-invariant output tensor, contraction with the highest vector of the dual of the passive coefficient fibre determines the whole tensor, by irreducibility. In both staged fibre bases this is coefficient slot 16. The [four-form row selection](../results/fk_eq40_20261031/physical-fk-frozen-universal-orthogonal-pair-20261120/divided-fourform-separating-rows.json) chooses 17 and 42 coordinate rows separating those highest-vector spaces, independently at both primes. The [gravity row selection](../results/fk_eq40_20261031/physical-fk-frozen-universal-orthogonal-pair-20261120/divided-gravity-separating-rows.json) does the same for the two metric blocks and the full vector-spinor block. All **121 Einstein and 314 Rarita separating coordinates** are now verified. These readouts are injective on the allowed output, not random combinations that might miss an obstruction.

The remaining job is to build the complete source bases in the compact layouts, apply the frozen curvature operator to the separating rows, and compare with the actual selected universal tensor including zero cross-metric curvature. The exact exponent remains **2 or 3**; none of these reductions gives the independent off-shell gauge arrow \(K\).

The [highest-coefficient continuation](physical-fk-frozen-highest-pair-curvature-20261120.md) replaced the full passive tensor with its single highest coefficient, including GPU proofs for all 298 directions of the Rarita PBW26 band and all 143 of the Einstein PBW25 band. The literal metric and four-form joins now cover 255 Einstein and 615 Rarita source directions; the Rarita curl and full inhomogeneous comparisons remain open.
