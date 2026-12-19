# Frozen upper primitive1408 pairings on the same constrained state

This is a two-row follow-up to primitive split seal
4106d3e7901a31dde089c5644fad6b4ad3e22c4de638b0b6828384a658cbb104.
That seal tested only the degree13 pairing and cannot decide bare17/19 rows.
No old producer or receipt is modified.

Read its normalized P13, regenerate and compare its sorted masks, and apply
literal invariant L three times. No gcd or independent rescaling is allowed.
Check each wedge by independent scatter/gather, all five highest equations,
and the full-coordinate identities

    Lambda L^k P13 = k(4-k) L^(k-1) P13, k=1,2,3.

Evaluate ONLY L^2 P13 at theta17 and L^3 P13 at theta19 on the full state

    Y=Q'_11 Q'_13 Q'_14 Q'_16 Q'_31 Q'_1 Q'_30 h0

at the same physical e10 momentum. Both existing constraint kernels and
Q-stability are inherited from the exact fixed-word survival seal. At17 the
source paths have four creations, and at19 five creations. Transpose-row
paths have three and two creations respectively. Retain all Gaussian
coefficients and the exact full Q'=partial-2i B_C theta action. Invariant
pairings are minus ordinary dots because both degrees are odd and W=-C.
Check that Weyl pairing identity on every mask in both output bases.

Source-oriented and transpose-row sums must agree. Delete a complete nonzero
coordinate contribution and require independently verified change when one
exists. Accept exact zero pairings with their nonzero controls. The source
word, order, momentum and charge normalization are fixed, not searched.

All coefficients use exact signed i64 Gaussian arithmetic. Each lift has at
most16 terms per coordinate; the previous coefficient bound gives a safe
pre-guard recurrence below 16^3*9900. A fresh maximum guard requires every
stage coefficient <=1e9. Before each witness sum, the GPU checks

    hn * binomial(7,c) * 2^c * max_abs(lift) * max_abs(h0) < 4e18,

where c=4 or5. Thus every partial atomic sum and deletion variant is safe.
Normal, memcheck, synccheck and replay must agree on exact report and payload;
every run holds the shared GPU lock. The shared helper is a byte-for-byte
prefix of the bound P13 producer before its main function, checked by runner.

Positive would prove survival of that particular upper extraction on Y, not
physical normalization or equality of source maps. Zero would reject neither
P13 globally nor every weighted-dimension chi/eta extraction. Combined with
the separate P3 filtration obstruction it would only show that the current
BARE17/19 1408 rows, and momentum multiples of those bare rows, do not
reproduce the nonzero560 value on this witness. Derivative-dressed lower-theta
rows in higher Spin(11) representations remain outside this gate.
No gauge quotient, target closure or irreducibility is certified.
