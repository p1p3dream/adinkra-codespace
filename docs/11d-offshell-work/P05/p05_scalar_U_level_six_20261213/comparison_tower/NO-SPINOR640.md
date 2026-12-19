# Correction: an absent spinor has zero derivative trace

The earlier fifth-harmonic step in LOOPS651 is withdrawn. Its
fourfold Casimir is 10(10+18)=280, not 300. The lower-predecessor
threshold for the mean is 56k+q(head)-280. At k=7 and head 1408
this is 247, attained by (7,3,1,1,1). Thus the coarse bound does
not force the upper neighbor. Do not use this argument at 640,
641, 652 or 653. The old diagnostic is not part of the proof.

Instead the second inventory at 640 has X twice the tensor of the
transverse vector with the sum of both half-spinors. Its 32 plus
288 decomposition agrees with [the direct screen](ten_band.log).
The vertex contains **no** Spin(11) spinor S [count](ten_627.log).
Therefore the diagonal derivative trace on S must be zero. Yet
[PFAFFIAN606](PFAFFIAN606.md) recovers absolute numerator 48.
Specifically the [forward traces](ten_pf640.log) are
(8,12,20,24,24,24), and

    11·8 - 9·12 + 7·20 - 5·24 + 3·24 - 24 = 48.

[Opposite half-spin control](ten_pf640_alt.log) uses the actual
tensor weights and all 1920 Weyl terms and gives -48. The sign
choice cannot change the obstruction. This does not exclude 641,
where S is present and the numerator has absolute value 3.
