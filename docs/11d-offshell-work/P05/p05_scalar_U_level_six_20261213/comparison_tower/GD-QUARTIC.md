# A real quartic obstruction space, filled by varying the cubic lift

For the mixed G+D map both theta-five scalar directions extend
**modulo the fifth power of the momentum ideal**. There is a
one-dimensional error space after imposing the natural Cartan
identity. Crucially, the cubic correction was not unique. Its
allowed variation hits this space even with D imposed. This
statement need not hold with the cubic correction frozen.

Use [the same comparison and notation](GD-CUBIC.md). The order-four
unknown has theta 13. As before the Cartan error at theta 12 is
in ker d4(0); the second error at theta 11 is not required to be
a cycle. Decompose Sym4 V into harmonic types indexed by k, each
multiplied by the proper power of p². Work in characteristic zero.

| k | target G | target D | rank d4 | rank G0 | rank (G0,D0) |
|---|---:|---:|---:|---:|---:|
| 0 | 2 | 2 | 0 | 2 | 4 |
| 2 | 9 | 8 | 1 | 7 | 15 |
| 4 | 14 | 12 | 2 | 12 | 24 |

The zero row uses the scalar arrows of [GD-ORIGIN](GD-ORIGIN.md).
For the other rows the [strands](gd_strands.log) and [opposite
strand](gd_small_strand.log) give exact character dimensions.
The last two k=4 ranks follow from minors and d4 G0=0. For k=2,
do not infer a characteristic-zero upper bound from a modular
nullity. Cartan Koszul duality pairs ghost 4, theta 12 at total
degree 16 with ghost 2, theta 4 at total degree 6. Indeed the
regular Artinian section has sixteen exterior letters, socle
degree six and a perfect multiplication pairing with trivial
Spin(11) top (see [SCALAR-JET](SCALAR-JET.md) and its references).
In the degree-six strand the traceless symmetric two-tensor occurs
once, just at ghost 2. Thus the dual cohomology has multiplicity
one. As both arrow ranks are bounded below by 7 and 1 respectively,
and their sum must equal 9 minus 1, both are exact. This proves
the joint upper bound 7+8 as well. In particular the only possible
obstruction to the joint step projects isomorphically onto the
one-dimensional Cartan error quotient at k=2.

## Why the obstruction is removable

Vary the order-three solution by p² times a vector harmonic in
ker F0 at theta 11. This leaves all equations through order three
unchanged. The order-four error changes by F1 of that variation.
In the Cartan row the k=2 projection is computed on the same two
extreme arguments as in GD-CUBIC. Normalize the product with
the highest square, i.e. take the coefficient of tag 10 squared
after removing the common p². The highest Cartan probe is the pure
fourth power, so multiply the pure cubic probe by the momentum part
of c31. Its tag 10 coefficient is 2 times exterior multiplication
by theta letter 1 in [the vector frame](gd_linear.rs). Reversing
the overall sign of the momentum term reverses the transfer without
affecting surjectivity. Traces do not contribute at this tag.
The variation is a Cartan cycle by differentiation of the complex
identity. No higher momentum term acts at the order under test.

Here is the exact lifting argument for the transfer. On the cubic
vector sector F0 has rank three in characteristic zero. Use the
same three rows as [the cubic certificate](gd_hjoin.log), restrict
to B columns 0,1,2 and the first short I column, and add the seven
quartic k=2 Cartan pivots. The combined map is

    (v,u) -> (F0 v, (G1 v)_harm2 + G0 u).

The upper right block vanishes. The last eight rows are the seven
G probes in [the joint log](gd_qjoin.log) after removing bit 31,
and mask 996186. The [reverse determinant](gd_qverified.log) is
807878885 modulo 2147483647. Thus the rank exceeds 3+7 over
characteristic zero. Equivalently the transfer on the kernel of
the three rows, which is the kernel of the full cubic vector map,
fills the missing dimension. No modular null vector has been
promoted without an upper bound. The [forward calculation](gd_freejet.log)
also checks the full cubic equations and exhibits a residue at
that mask. This is a variation of a jet, not an extra field.

Choose the variation to remove the class, then solve with the
order-four unknown. Even if the D error changes, the last column
of the table equals rank G0 plus the entire D target in every
sector. Thus the D error introduces no further condition.

## Checks

* [Extreme argument solver](gd_qsymbol.rs) at (k,ghost)=(2,4),
  (4,4),(4,3) gives the full [9](gd_qs24.log), [14](gd_qs44.log),
  [18](gd_qs43.log) columns. At (2,3) the original [cap](gd_qs23.log)
  is not a rank. A [short check](gd_qshort.log) gave only six
  directions. [Primitive rows](gd_qminimal.rs) remove proportional
  constraints over the working field, giving all eleven by
  [3224201 updates](gd_qminimal.log), under the unchanged cap.
* Use I3 at theta 9 with [multiplicities](gd_i_count.log) 8 and 10,
  [solve](gd_qadd.log), then wedge twice with the invariant two-form.
  These are sufficient columns, not an assertion that they exhaust
  I3 at theta 13. Use the extreme-argument injection and unit-pivot
  lifting from GD-CUBIC throughout.
* [Join](gd_qjoin.rs) and [check](gd_qcheck.rs) give the same
  ordered minors 310264698 and 154233814 by separate exterior sign
  implementations and reversed elimination. The first checker draft
  stopped on an [unsigned interval subtraction](gd_qcheck.log);
  the corrected version orders both endpoints, including the short
  root. Zeroing the transfer makes the bordered matrix singular.
  The fourth-order checker shares the representation frame, not
  an independent normalization. [Bank hashes](gd-quartic-banks.sha256)
  are relative to the same scratch directory. The previous cubic
  log and banks are referenced, not regenerated.

The result is local to this finite jet. Neither the number of full
scalar lifts nor freeness of C, let alone irreducibility, is decided.
