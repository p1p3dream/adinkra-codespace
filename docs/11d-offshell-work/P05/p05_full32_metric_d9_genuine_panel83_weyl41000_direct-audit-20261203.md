# Direct Weyl 41000: one scoped zero on row 83

The two new weighted upper pairs \((\alpha,\beta)\) in the sealed native normalization are **(0,0)** and **(28085,7797)** modulo 65521. The two weights were checked against the frozen top square of unit 8949, and the two copies shared one packet compression. The nonzero upper value 28085 passed a separate forward exterior evaluation. No old upper column was evaluated again.

The first copy is the only line in this two-copy plane with zero coefficient on the uncached direct Weyl 40000 pivot at this prime. Only that copy's lower fold was executed, with original coefficients **(1,0)**. It gives \(s_1=0\); since \(\beta_1=0\), the corrected value is **\(z=0\)**. The lower fold passed a nonzero literal left-branch check and 128 right transition coefficient checks. The raw right copy factors use the sealed norm units 39441 and 43241, with all trace and highest conditions preserved.

The two upper reads per copy cost **5,101,174** moves together. The selected lower fold cost **145,703** moves. This closes only the missing-pivot-free line at this prime. In particular the lower read of copy 1 (zero-based) and the missing old pivot contribution to it are still unmeasured. The natural 83-row unit **62750** and row-83 residual **34630** are unchanged. No literal 84-row carry or 84..87 run was launched.

[Audit](p05_full32_metric_d9_genuine_panel83_weyl41000_direct-audit-20261203.json) · [Detailed receipt](p05_full32_metric_d9_genuine_panel83_weyl41000_direct-20261203.json) · [Lower literal dots](p05_full32_metric_d9_genuine_panel83_weyl41000_direct-20261203-lower0-dots.json).
