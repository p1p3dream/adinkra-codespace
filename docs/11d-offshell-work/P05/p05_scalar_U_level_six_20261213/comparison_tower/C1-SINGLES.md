# One 4224 line with a detected row or 3520

In [MIXED](MIXED.md), [ORDER2](ORDER2.md), let the list contain a
nonzero 4224 row and at least one of

    5280, 28512, 45056, 91520, 160160, 3520.

Then its image cannot be free over the momentum germ. **Additional
rows are allowed.** Unlike an isolated-line rank test, every case
below uses only support bounds or containment in a fixed submodule.

## Common coordinates

Use [C,D](CARTAN-COORDINATES.md), i.e. row0+8 row1 and row1.
Coordinates are C+tD, with infinity denoting D. Generate a shared
raw highest-space bank before any equation restriction. [Character
input](c1_select.txt) gives n raw columns and m after gauge in
columns eight and six respectively. [Producer](c1_bank.rs) uses
the complete 166 positions up to last sign and the probes and
ordering of [CD-LOW](CD-LOW.md). Its four inputs partition by
one-based line number modulo four. Retain independent original
rows modulo 2147483647, horizontally for a pair. Dropping dependent
or later rows is safe for lower ranks. No identification of a
modular kernel with a specialized characteristic-zero kernel is made.
The four logs contain block counts and separate elimination costs.

[Lines](c1_lines.rs) and [library](c1_lib.rs): blocks 1 through 5
and 7 in the order above. With s the modular rank of the fixed
low row, reduce both C and D by the **same** fixed pivots. This
is elimination on the stack: retaining the nonpivot columns gives
the restriction to the full modular kernel in its free coordinates.
Rank gain k=m-s is enough. A nonzero k-minor at a residue forces
that position out of the support, using simultaneous specialization
of the original stack as in [MIXED-LOW](MIXED-LOW.md). We need not
find all minors. A missing full minor means unconditional retention
in the finite chart. Check infinity directly.

## Checks and the two transfers

[Guard](c1_verify.rs) checks 345 selected minor polynomials in 996
tests, the squarefree partitions, cached identical supports and
the two caps [log](c1_verify.log). For each family [] denotes
infinity, [1] the remainder of the finite chart, other factors
are ascending coefficients. [Price table](c1_single.log): 49
groups are empty or have a strict negative price on every allowed
position, using both alternating and interlacing checks. This
forces zero generic kernel, impossible by positive Tor. The other
two groups are 45056 and 160160 at **reduction** t=0.

For either such group, each of the fifteen supported positions
has m-s exactly equal to its count for G with that low equation
in [G-LOW](G-LOW.md). This uses the rank of the low equation alone.
Its kernel contains the regular scalar copy of [SCALAR-BRIDGE](SCALAR-BRIDGE.md)
since that copy is killed by G and the low equation. Thus at each
of the fifteen positions the low kernel equals this copy. Outside
them the stack has zero kernel. The entire joint kernel is therefore
contained in the scalar copy, even if t is nonzero. SCALAR-BRIDGE
excludes freeness for any such subkernel. This makes no assumption
that t equals its reduction.

Standalone Rust 2021 optimized with checked overflow. Use c1_select,
c1_bank on each c1-i.txt, c1_lines on the four streams [digests](c1-bank.sha256),
then c1_groups and c1_verify. The wider exploratory price search
hit its fixed iteration guard at family 16. Only complete families
1 to 5 and 7 from its saved prefix are used here; no failed search
counts as a certificate. In particular the three pure 1144 routes
and nonendpoint 1408 and 10240 are separate questions.
