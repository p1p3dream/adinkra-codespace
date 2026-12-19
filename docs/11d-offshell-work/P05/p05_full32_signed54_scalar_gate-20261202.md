# The signed 54 positive plus 1 negative rest carrier fails the metric arrow

For a constant real Spin(10)-equivariant signed isometric compression, the metric trace matches but the traceless metric fails. The squared projected literal arrow is at most \(4/3\) on the pinned unit product, versus \(2\) required. In the reduced intertwiner norm this is \(4<6\).

| Ordinary type | \(S\otimes1_-\) degrees | \(S\otimes54_+\) degrees |
|---|---|---|
| Metric trace | \(0,16\) | None |
| Traceless metric | None | \(0,4,8,12,16\) |
| Three-form | \(2,14\) | \(2,6,10,14\) |
| \(16_+\), \(16_-\) | \(1\) and \(15\) | None |
| \(144_+\), \(144_-\) | None | \(3,7,11,15\) and \(1,5,9,13\) |

For \(h=sI\) and unit real \(q\), \(F(q)h=sE(Jq)/2\) has signed squared norm \(-45s^2/2\), equal to that of \(h\). The real normalized scalar vacuum pair has its full Clifford image in the degree \(1/15\) trace-spinor pair and matches all charge inner products by the Clifford identity. It defines a common real isometry for both trace arrows.

For traceless metric take mode parameters \(a,b\in\mathbb C,c\in\mathbb R\) with \(|a|^2+|b|^2+c^2=1\) for degree pairs \(0/16,4/12\) and degree \(8\). The archived squared output coefficients in orthogonal \(144_-\) degrees \(1,5,9,13\) sum to
\[
 |a|^2+\frac{13}{4}|b|^2+4c^2\leq4.
\]
The checker derives this bound from the recorded exact highest-weight overlaps and norms, and independently recomputes the exterior degree character. The ordinary chiral map on the product has \(FF^\dagger=6I_{144}\), because its trace is \(16\cdot54\). The pinned product output is \(2\), so the product has squared channel projection \(1/3\). An isometric readout in the purely positive target block cannot raise \(4/3\) to 2. The positive gravitino embedding would need squared norm at least \(3/2\), but the negative block has no \(144\) and the actual squared norm must be 1.

This fails before any three-form fit. It does not exclude independent algebraic readouts, different endpoint identifications, or other Lorentz or null architectures.

Replay:

    out=$(mktemp)
    python3 scripts/offshell11/p05_full32_signed54_scalar_gate.py > "$out"
    cmp "$out" docs/11d-offshell-work/P05/p05_full32_signed54_scalar_gate-20261202.json

Receipt SHA-256: 835e0c7b13b01955445a04b6e2cdcb75d27dab322193f74c838c4a0f351a57e4.
