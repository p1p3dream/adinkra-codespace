# Native cofactor continuation of the saved independent-axis N[3,2] polynomial

The run starts from the verified 22,598,919-record angular polynomial at SHA-256 e282e6311bc1d019e96ecb782c9a281a32807a504c4b4d1811009dc00fde9082. It does not regenerate an angular power, create a text bra, lift the old path's guard, or start a different coefficient.

The native top stage streams the two active \(q_0\) insertions and does a bounded modular merge ordered by theta word, spectator and lambda monomial. The request stage reads complete theta-word/spectator groups, performs the active harmonic projection \(H_4\) inside each group, and contracts the resulting signed cofactor requests. Stage commits advance offsets only at input-record or complete-group boundaries, respectively. All requests are globally merged on their full theta/lambda key. The native sparse cofactor evaluator counts this stream in independently checkable hash-bound ranges. The total disk budget remains 6 GiB and each live request map remains below the 450,000-key cap.

The small direct comparison uses 144 identical supported input terms in both implementations. Sixteen actual top groups cross input spill boundaries. The resumed request run pauses after eleven complete groups; its merged request file is byte-identical to the uninterrupted file and exactly equals the direct reference dictionary. The Python integer reference and native sparse evaluator give the same final scalar \(50195\bmod65521\). Only after these checks passed did the full native top stage begin.

The top stage consumed all 22,598,919 sealed input records and produced 20,798,656 terms. The request stage consumed all of those, in 128,131 complete groups, and produced 10,713,577 unique request keys. All 108 cofactor ranges were counted exactly once. Independent recombination of their modular checkpoint sums gives the raw residue \(58249\); twelve integer reference coefficient checks pass.

The independent coefficient is **\(54864\bmod65521\)**. The orthogonal coefficient is **\(N[3,2]=19487\bmod65521\)**, and the switch partial becomes **\(42444\bmod65521\)** with \(N[4,2]\) and \(N[3,3]\) still missing. The run took 227.90 s and command max RSS was 840,728,576 bytes, including the Python integer sample control. Stage disk peaks were 602,856,204 and 429,904,284 bytes. No later coefficient was started.

The orthogonal coefficient is obtained from the verified ten-monomial transfer \(49961(N_{32,\mathrm{ind}}-8011)\) modulo 65521. The independent value here is the **raw independent-axis average** in finite-comparison normalization, before the \(99/80\) decomposition prefactor.

The native stage and hash-bound ranges are retained in /tmp/p05_n32_native_20261203. [Receipt](p05_full32_nonminimal_metric_n32_native-20261203.json). Checkers: p05_full32_nonminimal_metric_n32_native.py and p05_full32_nonminimal_metric_n32_native.cpp, with the existing sparse cofactor stage.
