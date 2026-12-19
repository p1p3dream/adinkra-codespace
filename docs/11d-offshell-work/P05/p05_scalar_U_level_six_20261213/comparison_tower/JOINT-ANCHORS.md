# A mixed exclusion that survives adding equations

Keep the [ordinary strict quotient contract](MIXED.md). Suppose
the generic kernel of the output map is contained in the common
kernel of the following three tests:

* G, the Cartan projection of D3;
* the 36960 second anchor (0:1);
* the 4224 second anchor (0:1).

Then **no such quotient is momentum-free**, even with further
strict covariant equations. Unlike [the isolated plane
test](PLANE36960.md), no lower multiplicity of the kernel has to
survive the extra equations.

For example one can include the full 36960 plane and any 4224
line x:y with y != 8x. Or include 274560 together with any
36960 line x:y with y+x != 0 and any 4224 line r:s with
s-8r != 0. Indeed G can be replaced for its kernel by the 36960
line 1:-1, or by 274560. On its kernel the remaining rows
reduce to the second anchors by [CARTAN-COORDINATES](CARTAN-COORDINATES.md).
No converse is assumed.

## A support bound, not an exact nullity claim

[Combined reader](joint_anchors.rs), mode both, puts the two
36960 rows and the second 4224 row on the **same** cubic highest
variables, using the signed point convention of PLANE36960.
The latter two 36960 and 4224 outputs are not inferred to be
independent. Use the 8 and 4 probe constructions respectively.
Only necessary tests and modular lower ranks are needed. The two
negative types of PLANE36960 were [read first](both-narrow.log).
The 4224 condition actually removes both, so the old negative
multiplicity proof cannot simply be reused. [The complement](both-rest.log)
is disjoint. Each log contains only the ranks on its own slice.
The [join](join_anchors.rs) checks every raw dimension against
the character and removes every input weight exactly once.

In the notation of PLANE36960 the kernel on Y can have only
the following D5 types. Write their multiplicities a through g
in this order (all weights doubled):

    (4,0,0,0,0) (6,0,0,0,0) (8,0,0,0,0) (8,2,0,0,0)
    (10,0,0,0,0) (10,2,0,0,0) (10,4,0,0,0)

Their upper bounds are (4,1,1,1,1,1,1). Further equations can
only decrease the bounds. In particular neither oriented spin
type nor a singlet can be added by passing to a submodule.

## Five rows of a character separator

If the image were free, the vertex kernel M(0) would restrict
to F X + Res(55 + 32 + 1), with X supported as above. None of
the following B5 multiplicities sees that Tor correction. Form
their sum with the indicated nonnegative weights. The
[results](join_anchors.log) agree under triangular interlacing
inversion and the short-root Weyl difference independently.

| B5 | weight | contribution before weighting |
|---|---:|---|
| (4,4,4,2,2) | 3 | -a+b-c-f |
| (6,4,2,0,0) | 3 | -b+c-d-f-g |
| (4,0,0,0,0) | 1 | a-b-g |
| (5,1,1,1,1) | 1 | a-c-g |
| (5,5,3,1,1) | 1 | -e-f |

Their weighted sum must be nonnegative, but equals

    -a - b - c - 3d - e - 7f - 5g.

Thus X=0. This too is impossible: M is a submodule of the
torsion-free ordinary N, hence zero if generically zero, whereas
a free image would leave M with the nonzero positive momentum Tor
of N. This proves the exclusion for every indicated enlargement.

Build with Rust 2021, -O and overflow checks. The two arguments of
joint_anchors are both narrow or both rest; use just the rank
lines starting with a bracket. The final join takes no arguments.
The separate mode G42 drops the 36960 second anchor and cannot be
substituted for this test. No universal gauge or action claim.
