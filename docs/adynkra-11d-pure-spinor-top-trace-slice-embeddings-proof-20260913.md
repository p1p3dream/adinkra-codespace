# Small exact slice intertwiners for the minimal trace

The v1 slice producer starts from all four relevant highest vectors in the
certified exterior inventory: the incoming (02002), the top (02003), and
both (03001) copies. Holding the first two orthogonal weights at their
extreme values leaves the Spin(7) simple roots numbered2,3,4.

It simultaneously lowers each theta seed and the highest polynomial x0^m
in eight commuting variables, for m=2,3,1,1. The exact generated polynomial
spaces have dimensions35,112,8,8. These are the trace-free harmonic sectors
inside symmetric powers2,3,1,1 of the eight-dimensional spinor. The embedding
is defined by sending x0^m to the selected theta highest vector.

At every weight, new polynomial columns are accepted only when independent
modulo65521. Dependent columns are reconstructed rationally and verified by
exact integer identities in BOTH the polynomial and theta spaces. Scaling
normalizes the pair jointly, never the two sides independently. After the
lowering orbit is built, every raising and lowering action for all three
simple roots is checked again without permitting further basis extension.
This supplies a finite exact intertwining certificate for the slice.

| m | theta degree | dimension | exact residual coordinates | max normalized coefficient |
| --- | --- | --- | --- | --- |
| 2 | 10 | 35 | 108487 | 8 |
| 3 | 9 | 112 | 8650 | 66 |
| 1 | 9 | 8 | 853 | 2 |
| 1 | 9 | 8 | 853 | 2 |

All residuals vanish. Memcheck, synccheck, normal and replay pass with identical
payloads. An unused local pivot-array compiler warning does not alter the
result; no compilation failure occurred. All linear arithmetic runs on GPU.

This is not a complete Spin(11) tensor expansion. It is the extreme-weight
slice needed to compare the three invariant top polynomials. The supplied
highest seeds already carry their full Spin(11) labels from the inventory.
Next: form the invariant pairings on these small slices, apply the actual
Koszul differential, solve the1->3->1 complex, then normalize a dual trace.
Neither a trace functional nor irreducibility is claimed by this receipt.
