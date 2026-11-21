# Physical F/K: complete higher-band vector-gauge four-form solve

Date: 19 November 2026. This is the weight-five curvature band of the relative dual-spinor vector gauge trial, not the missing leading physical curvature at weight three and not the full physical target gauge quotient.

## Eight maps built and tested together

The [leading-band result](physical-fk-vector-hook-closed-fourform-gate-20261119.md) excluded the leading closed four-form in this trial. The next regular three-form potential has weight 3 when the spinor derivative has weight 1, momentum has weight 2, the gamma-traceless (H) has weight 0, and the independent (Psi) has weight 1. Its exact Hom dimensions are (4+3+1) for (D^3 H, pD H, D^2Psi).

The GPU starts from signed Clifford contractions using metric pairings and antisymmetrization on the output. It screens 57 equivariant contraction types described by 56,064 compact tensor records. Exact projected-column sketches give the four independent leading (D^3H) symbols and three independent (pD H) symbols at both admissible primes 65,521 and 65,537. These ranks saturate the independently computed Hom dimensions; the (Psi)-only column is nonzero and disjoint. Thus the chosen columns span the complete eight-dimensional space at this weight.

For each column the GPU computes (qwedge A(KXi)) at component (0123), on all eleven vector parameter coordinates and all **1,945,482** formal PBW rows. Here (q=ip/2) is a rephasing for integer arithmetic, and the scalar candidate is normalized with (i/2) so its response has integer coefficients. All tensors are equivariant in the tested relative dual convention. If the one component is zero for every source and all momenta, the image must be zero in the whole irreducible four-form target. This is not a fixed-momentum check.

## Exact result

The exact integer Gram has rank **3**. The potential kernel has dimension **5**. Remove the one nonzero potential that is identically (qwedge B_2) and gives zero curvature; the resulting closed-curvature kernel has dimension **4**. The potential-only line is exhaustive: the polynomial Koszul identity reduces its construction to the unique constant-in-(q) first-(D) (H)-to-two-form map. The momentum-free (D^3H) and (D^2Psi) pieces cannot be in that line.

In the frozen contraction order ((0,3,4,6,51,53,54,56)), the four independent representatives modulo that exact line are:

```text
(  2,   25,   5, 2, 0,   0,  0,    0)
(464, -481, -17, 0, 0, 480,  0,    0)
( 18,  -17,   1, 0, 0,   0, 80,    0)
(242, -253, -11, 0, 0,   0,  0, 1440)
```

Closure holds by construction, (qwedge qwedge A=0). The last representative has a nonzero independent scale-source curvature at (H=0), so it cannot come just from derivatives of (X_{[2]}) and (X_{[5]}), which vanish on that input. There are at most three hook-descended potential channels at this weight by character count: one from the 429 and two from the 4,290, all of (D^2 X) type. It is not yet established whether those span the other three lines.

## Replay and limit

The RTX 4090 gauge and Gram pass took **0.14 s wall time** in the ordinary run, excluding compilation, tensor-template generation and verification. The maximum absolute gauge coefficient was 46,080. Normal and repeat outputs match byte-for-byte, as do memcheck, racecheck and synccheck outputs for the gauge pass. A mutated PBW crossing sign changes the Gram and breaks at least one of the certified kernel identities. Independently, the scalar Gram diagonal is (11cdot4cdot16cdot22^2=340736), as reproduced by the device. The [exact receipt](../results/fk_eq40_20261031/weight5-fourform-vector-gauge-kernel.json) binds the source, inputs and test outputs; SHA-256 `5231e87829e3477982573e16014166ef835fbf942816a707dd39055bdcece3e9`.

The result is positive for **higher-derivative vector-gauge descent**. A higher-weight correction cannot cancel the lower-weight obstruction under this homogeneous gauge map, and the four survivors have not been matched to the normalized physical gravitino and Einstein descendants. The next useful comparison is to separate the hook descendants from the scalar-dependent class and test those in a consistently graded curvature/equation diagram. The full physical (F), target (K), and physical 77-column result remain open.
