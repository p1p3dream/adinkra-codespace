# Complete small gauge-section benchmark

September 12, 2026.

The exact test algebra is `Cl(1,1) graded_tensor Lambda(r_0,r_1,r_2)`.
Its regular module has dimension 32. The constrained source J^2 has
dimension 16. The physical module has dimension 1|1; the radical acts
as zero and the two active odd matrices generate Mat_2(R).

The seed sends `r_0 wedge r_1` to the even physical basis vector and
sends the other two radical pairs to zero. The comparison is
`F(a tensor t)=a m(t)` on the second radical layer, and kills J^3.

The trace section, with denominator two cleared, is

```
2L(even) = (1-q_0 q_1) r_0 r_1,
2L(odd)  = (q_0-q_1) r_0 r_1.
```

The four polynomial gauge generators are

```
(1+q_0 q_1) r_0 r_1,
2 r_0 r_2,
2 r_1 r_2,
r_0 r_1 r_2.
```

The device builds all 128 columns of their full A-span, not merely the
four initial columns. It verifies the complete Clifford relations,
source constraints, all physical comparison intertwinings, F K=0,
F(2L)=2I, and active-complement linearity of L.

The gauge span has rank 14 at three primes. Its containment in ker F
and the explicit rank-two comparison give the matching characteristic-zero
upper bound, so it is exactly the complete gauge kernel. Dropping the
first generator reduces the rank to 12 at all three primes.

The stacked radical action has rank 28, hence four-dimensional annihilator
J^3. The comparison kills this annihilator. The stacked radical-pair
constraint has rank 16 and gives exactly the chosen sixteen-dimensional
source. The matrices' explicit exterior supports supply the upper bounds
for these modular ranks; they are not rank extrapolations.

The active section has zero intertwining residuals. Its radical action
has four nonzero entries, correctly detecting that it is NOT a section
for the full supersymmetry algebra. Changing the section sign produces
one nonzero F L residual. These controls distinguish an active section
from the forbidden full splitting.

Source: `cuda/scalar_gauge_section_benchmark.cu`.
Receipts: `results/scalar_gauge_section_benchmark_v1`.
Full memcheck, full custom-kernel racecheck, and two ordinary exact replays
pass. All matrix construction, products, and modular ranks are CUDA.

This is a structural benchmark for the gauge-generation proof, not a
new physical 4D supergravity example or a replay of the 11D source matrix.
It does not test the singular-origin saturation step; that step has the
separate algebraic denominator and ideal-membership proof.
