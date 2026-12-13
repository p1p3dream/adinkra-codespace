# Supersession: aligned second-normal Euler-square scale

The independent aligned factorized computation now agrees with the
separate exponential/log evaluator. The original receipt remains intact
in p05-second-scalar-l44. Only its first of six branches was wrong.

In the raw block expansion, s^(-E)=(1−2δ)^(-E/2).
Its second coefficient is E(E+2)/2 over the coefficient field, not
integer truncation. The old theta.rs evaluated e*(e+2)/2 on an integer
even when e was odd. On the no-substitution k=0 branch, raw total
theta parity equals the selected left b parity (the right active
plus radical parity is even in the signed seed). Exactly half
the ordinary left trace is odd, and each of those terms was rounded
down by 1/2. The lost contribution is therefore 1/4 times the
normalized untransported read +1. No other branch uses this
division, so all other five residues are unchanged.

Corrected Rust uses the field inverse of 2. The aligned six
branch values modulo 65521 are [26591,1708,31388,826,33149,49721],
hence the grouped k0/k1/k2 values are [59687,33975,49721] and
their sum is 12341. The difference from the old first value is
49141, exactly 1/4 in the field. This remains one raw cubature
node, not a full Reynolds-projected scalar.

The separate Euler-moment program had the same integer truncation
pattern when assigning the average polynomial factor at fixed
detector mask. It now uses rational arithmetic before multiplying
the archived signed detector terms. Its corrected exact Euler-only
result is 1304575276977576705901068955271837 /
1008100424434709152444672220160; its reduction matches 26591.
The formula tr_norm(E_A²)=68 was not at fault.

The corrected input/output and small source copies are listed in
SHA256SUMS. No other archived receipts were changed.
