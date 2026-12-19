# The vector window and the single-pair test

Under [the same hypotheses](PFAFFIAN606.md), with no grading on the free
deletion, D is at least 615. Here D = rank_T C / 65536.

## A vector costs a spinor at every size

In the actual vertex module, write m(T) for Spin(11) multiplicity.
The one-letter map from spinor sources to vector outputs has full
multiplicity rank, and the same holds for 320 sources. In particular

    m(V) <= min(m(S), m(320)).

Indeed a nonzero kernel of the dual map on vector multiplicities
is stable under f0*, so would contain a nonzero vector functional
killed by f0*. Here and below take the whole equivariant copy.
Restrict to its largest nonvanishing J depth k, then pull back along
the k-letter map from a head on which it is nonzero. This gives
a primitive tensor because the invariant trace acts by f0.
The [one-letter window](SPIN-JET517.md) applies without the original
singleton hypothesis: the mean lies strictly between 55 and 99,
so both S and 320 must occur in the predecessor projection. Neither
can have been killed on the entire module. The [integer check](ten_615_check.log)
tests all 15 possible constituent means from the separate subset table.

Also the one-letter image of any scalar lies in the multiplicity
kernel of S to V: the composite uses the symmetric vector bilinear
on two spinors, whereas vertex charges anticommute. Thus if m(S)=m(V)
**every scalar is in the socle**. A different useful identity applies
when m(S)=m(1): the one-letter map S to scalars is then a multiplicity
isomorphism, by generation and uniqueness. The composite from scalars
back to scalars is the skew spinor form times a fixed nonzero multiple
of f0 on that space. Consequently every scalar killed by f0 is in
the socle in this case too.

## One scalar and just one copy of either pair type

Let a be the sole scalar. Assume either 165 or 330 is simple in M.
Its single copy is used below a by [PAIR-GATE](PAIR-GATE.md).
Hence the corresponding two-letter product **on** a vanishes.
Also f0 a = 0. Every triple on a is therefore primitive and lacks
the specified pair on any two slots. This forces it to vanish:
the two primitive triple types 1408,3520 have respective pair means
300/3 and 328/3, strictly between 96 and 112
([arithmetic](ten_606.log)). Thus J³ a = 0. Freeness on nine
exterior charges places a at depth at least seven; its primitive
depth must be 11 or 13. [ONE-SCALAR](ONE-SCALAR.md) from this point
requires at least three copies of one of the two possible head types.
The same conclusion holds for a sole socle scalar without any
pair-count assumption.

## Coverage

In [the inventory](ten_sieve.log), 606a has m(V)=m(S)=2, 606b
a single 330. Both have only two of each head. 607 fails the
four-slot test. 612 has three vectors but one spinor. There are
no intervening survivors. No existence claim at 615.
