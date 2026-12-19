# The simultaneous 4224 plane fails the scalar test

The line argument in [ROTATION4224](ROTATION4224.md) alone
does not settle this case. Instead apply the kernel-character
test of [PLANE36960](PLANE36960.md) to both 4224 copies.
Their joint image is not free over the complexified momentum
germ.

Use the same raw cubic dual probes, ordered signs and integer
word reconstructions. Change the output to row4224_0 and
row4224_1. The restriction of the output (3,3,3,3,3) to D5 has
the four types (3,3,3,3,j) with j = -3,-1,1,3 in doubled units.
All four lowest vectors have first-four sum -12. The B5 lowest
weight space generates by positive raises, and to stay on this
slice one must omit the crossing simple root. The resulting
Levi string is trivial on A3 and has length four on the short
root, with distinct last weights. Hence exactly four probes
suffice on each copy. They are precisely the four lifted tests
in [the reader](plane4224.rs), which uses no crossing and
finds four independent rows. The highest systems therefore
compute actual joint kernels when solved exactly.

For the B5 scalar, all terms with positive coefficient contribute
at most 168 using the [modular bounds](plane4224.log) on X.
The [integer rank reader](slopes36960/src/bin/negative4224.rs)
constructs exact string bases, checks them, and stacks both
anchors before arbitrary-precision elimination. It confirms the
[22 negative types](negative4224.txt) at the ranks in
[the exact log](negative4224.log). These are all types with
negative contribution and nonzero allowed multiplicity, pairing
last signs as before. The [join](join4224.rs) matches these
records, verifies the input string dimensions against the raw
character, and recovers the scalar coefficient by both the
short-root difference and inverse interlacing [log](join4224.log).
Include the trivial representation once from positive Tor:

    mult(1, M(0)) <= 1 + 168 - 171 = -2.

This is impossible if M is a momentum summand. For reproduction
use Rust 2021, optimized with overflow checks, and the Cargo
project in slopes36960. Run plane4224 without arguments, the
negative4224 binary on negative4224.txt, and join4224 on
plane4224.log, saving logs under the corresponding binary names.
Receipt verification alone requires no elimination.

## Scope after both pencil decisions

All **isolated output types** in the homogeneous two-letter
inventory now fail, including every nonzero multiplicity
subspace. For the ten single types see [REDUCTION](REDUCTION.md).
For 1408 and 10240 see [MIXEDPAIR](MIXEDPAIR.md). For 4224
use the line argument and this separate plane result; for
36960 use [ALL36960](ALL36960.md). Further mixed exclusions
are in [HEIGHT42](HEIGHT42.md).

This does **not** establish a theorem for arbitrary simultaneous
outputs of inequivalent types. In particular additional rows can
decrease negative as well as positive terms in the character test.
No assertion about all local gauge complexes, global kinetics,
or strict 11D off-shell irreducibility follows. The 256 nonzero-null
states, ordinary 583 at the origin, and 329273 matched-image
defect remain separate.
