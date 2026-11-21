# The known q1 tensor-spinors cannot repair the 144 source residual

The unique q<=2 trace16 source line is not, by itself, a full old
gravitino bridge. At `p=z`, its transverse `144+` and `144-` source
responses have zero `M_+` and `M_-` residual but 54,526 nonzero
`N_old` cells for both constrained-source branches. Its `Fhat120`
image is nonzero on 8,703 cells per chirality. A nonzero curvature
image does not compensate for failure to enter `C_sigma`.

The normalization of this test is exact. The theta17 `10001` highest
source on `v1 tensor e_s` has factor `11/2` relative to its saved
pure-gauge `G` column. Each theta21 `30001` transverse source payload
is six times its corresponding gauge-normalized source. The theta19
`01001` source copies have abstract projection factors `+2/9` on
`144+` and `-1/9` on `144-`. Multiplication by 18 clears every
denominator, giving common factors `99`, `3`, and respectively `+4`
or `-2` in the sparse row calculation. The three producer families
have exact highest-weight, Weyl, and source-mask checks bound in the
receipt.

The two q1 theta19 `01001` copies have `N_old` rank one on either
`144` chirality; their source combination `copy1+4 copy2` is the
already-sealed constrained 288 bridge. Adding the trace-survivor
residual raises `N_old` rank to two. For example, at `144+` the
two-row minors using `N_old` cells 5,363 and 154,126 are

```
C_+: -116547919040682649033113600
C_-: -154506697483588377300172800.
```

Both are nonzero. Opposite-chirality minors are also nonzero and
recorded. Hence no combination of the trace-survivor line with only
the two known q1 `01001` maps enters `C_sigma` on the full transverse
gravitino. The exact partial receipt is
`psi-transverse-144-stream-v1/partial-144-rank.json`, SHA-256
`0116d9ac6c00e8a13815bf24906aba7265692dd0cff70f9dfd138c306b2a3b33`.
The q0 and q2 transverse producers also pass byte-identical normal,
replay, memcheck, and synccheck runs in both chiralities with zero
sanitizer errors; `partial-144-seal.json` has SHA-256
`10cce97bacacc4bade251d035effd3e5419a9c3e126b3c6cf34fc9d553fabe78`.

The q2 gauge-inert theta21 `01001` and two `11001` channels have not
yet been included. They are the remaining source-correction directions
for this homogeneous q<=2 family. This result neither excludes their
cancellation nor establishes a full320 map, null physical128
retention, or off-shell closure.
