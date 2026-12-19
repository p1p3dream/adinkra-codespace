# Row 7 pre-terminal gate

No physical seed input is opened. The only archived numerical reads are
the 912 saved numerical responses for the old120 normalization control
(straight, correctly migrated, and deliberately wrong-grade, in that order
for each of 304 immutable covector entries).
Do not replace these with the frozen w=192/63 subset, which does not
cover all Ward-generated compact masks.

`stencil/terminal-weights.json` consists of sorted unique [packed_key,residue]
records; key = r<<28 | j<<24 | t<<16 | u<<8 | w. The input A stream is the
sealed Ward covector. The B stream is emitted as center-unscaled.json, with
the signed transposed center map including r_source=4-r per term and phase
(-c)^(popcount(t)+popcount(u)) (-1)^(r+popcount(t)popcount(u)) times the
four archived monomial coefficients. The two supports here are disjoint,
and the combined result was reassembled in reverse stream and row order as
a cancellation/order check.

The packet factor is 17897. Multiply the A stream by 59568 and the B stream
by 30327, meaning packet*(A-cB)/8. Old120 projector scale is in the Ward
weights. The geometric-plus parent is the negative center combination.
The odd half-trace identity reduces to one branch and contributes no second
divide-by-two. The external ell conversion is +1/4 with no /c, retaining
ell_order=-2 without inserting an additional delta. To evaluate the
combined file in a later separately authorized stage, use its weights
directly: none of these normalization factors should be applied again.

Cost plan: for each chart (t, parity(u)), process its planned ordered keys
or signed linear equivalent. A query's sector is (r,u,w xor t xor
2^min(j,15-j)). In a fixed fold sector at most 256 native theta masks can
occur: for each upper octet the lower octet is uniquely determined.
The pinned dual-frame route needs at most one candidate slot visit and
three covector lookups per mask. Count up to 1,024 of these visits per key,
and separately meter seed index construction and dense dual chart build.
The existing eager all-512-chart program is only an algebra reference;
the quoted bound assumes the same formulas with a single generated chart
at a time and a keyed sector index. Each chart has 65,535 recurrence pairs
and 65,536 normalizations; no archived values are needed to derive any
bound. Pass execution/resume, physical terminal time and terminal memory
high-water have not been measured or authorized here.

The independent audit executable checks that every ordered stencil key is
owned by exactly one priced pass, with the correct per-pass and global
byte hashes, and exhaustively checks all 65,536 theta masks for the fold
multiplicity. No new seed values were used in either executable.
