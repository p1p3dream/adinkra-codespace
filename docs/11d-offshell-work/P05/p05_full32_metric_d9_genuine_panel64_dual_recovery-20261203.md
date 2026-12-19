# Folded dual recovery of the missing 31110 carry

The missing symmetric-traceless (31110) (q_0h) read, left copy 1 and raw right copy 0, is **((48378,4156,42811,50193))** on natural rows ((64,65,66,67)), modulo 65521. The raw right norm is 40360. The new response completes all 22 kernel columns on this panel without repeating the forward exterior traversal that hit the cap.

The right response was rebuilt once because the original checkpoint did not store its in-memory descendants. It matches the archived normalized right cost and norm. The 1,102 folded packets retain their literal row and sign convention. Each row's covector is transposed against both highest vectors in one traversal. The pairing with left copy 0, a byproduct of that traversal, gives the already committed control ((0,24611,0,54726)) in the same order. It did not incur a repeated left-0 descent.

The existing 84 literal cells are unchanged. The four disjoint adjoint checkpoints used 4,471,504 exterior moves in total and a shared right read of 2,364,182 moves. The largest transaction, including the shared right cost, used 4,440,955 moves. The job took 8.49 s and at most 222,281,728 bytes RSS. Weight 57639 on the new read changes the partial kernel sum to ((39524,17242,327,57735)); the grouped direct term is separate.

[Replay audit](p05_full32_metric_d9_genuine_panel64_dual_recovery-20261203.json) · [Folded dual ledger](p05_full32_metric_d9_genuine_panel64_dual_recovery-20261203-ledger.json) · [Spliced panel checkpoint](p05_full32_metric_d9_genuine_panel64_dual_recovery-20261203-splice.json).
