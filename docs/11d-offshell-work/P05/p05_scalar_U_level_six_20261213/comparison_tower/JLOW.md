# The one-flip detector with lower rows

Use [ORDER2](ORDER2.md), [J369](J369.md) and [G-LOW](G-LOW.md).
A list containing J=302016 and **any** of 5280, 28512, 45056,
91520, 160160, 3520, or the literal 1:0 line of 10240 cannot
have free image. This includes extra outputs. The 5280 argument
requires a separate test for enlargements.

## Shared calculation

Write K for the kernel on N. Count the generic multiplicity X per
charge simple. Bound K intersect ker G with the corresponding
[G ranks](g_rank.log); add a bound on G(K), not an independent
copy of ker J. By [PENCIL](PENCIL.md) only 19 last-sign-paired
positions can contribute to G(K). [Reader](slopes36960/src/bin/jlow.rs)
uses the [extended cubic frame](jlow_frame.rs) through seven occupied
first-four bits, the exact ker J construction of J369 and the low
operators of G-LOW. The earlier short frame stopped in preflight.
The occupation truncation is a word-construction limit, not a
multiplicity bound. Stencils are substituted back into the inputs;
integer string lifts and J equations are tested before contraction.

[Table](jlow.log): row 0 is G restricted to ker J. Rows 1 through 11
are 5280, 28512, 45056, 91520, 160160, 24960, 3520 and the two
anchors each of 1408 then 10240. These are separately reduced;
for combinations use the **paired** pencil lines preserving operator
and output-mask keys. Deficit i is rank([i;0])-rank(i) in vertical
notation. This bounds G(K) even for incomplete output tests.
[Reverse integer check](slopes36960/src/bin/jinspect.rs) on the stored
rows checks 209 deficits and rejects 121 out-of-span mutations
[log](jinspect.log). This is not a second physical evaluation.

* 28512, 45056, 91520 or 160160: every deficit zero. Add G without
  changing the kernel, contradicting [GD-HOOK](GD-HOOK.md).
* 3520: the only extra possible position is 40000. On the resulting
  five positions the nonnegative B5 functional
  [22200]+3[22222]+2[33331] has costs -1,-1,-1,-5,-6.
* 10240 at 1:0: only 44400 and 62220. The functional 3[20000]+[40000]
  gives -1 on both.

The [support join](jlow_support.rs) checks both signs and compares
descending interlacing with an alternant [log](jlow_support.log).
The functionals miss the Tor terms. Strict negativity excludes any
nonzero X and the empty case is impossible by torsion-freeness and
positive Tor. Negative costs are applied to actual multiplicities,
not upper bounds.

## Why 5280 needs two arguments

For J with 5280 the 23-position upper bound admits positive
subcharacters. But the nonnegative combination

    2[55551] + [66622] + [75533] + 2[75551]

avoids all Tor terms and costs at most zero everywhere, with cost
-1 at 71111. See the first forced face in [the calculation](jface.log)
([reader](jface.rs), which prints twice this functional). Thus
freeness requires X(71111)=0. For just this pair it is at least **3**:

* The ordinary incoming comparison gives 47 raw minus 25 incoming
  and ideal, i.e. 22. G has rank 4 and the J kernel on its image
  has dimension exactly 1 by PENCIL, also witnessed by the lifted
  raw kernel of dimension 44. Thus J has rank 3, not merely a
  modular lower bound.
* 5280 restricts to 3333 with final entry ±1, and 3331 with final
  entry ±1. Its target times F has multiplicity **16** at 71111 by
  [signed Weyl folding](j5280_target.rs), [output](j5280_target.log).
  Hence the joint kernel on Y contains at least 22-3-16 copies.

Additional equations might remove this lower bound. Instead use
the nine possible positions of G(K) from column 1 of the deficits.
On these positions restrict any new equations to the **joint**
raw kernel of J and the 5280 probes.

1. [Exact added rows](slopes36960/src/bin/jextra.rs), [results](jextra.log):
   in order 24960, pure second 1408, pure second 10240, nonzero first
   1408, nonzero first 10240. For a pair U,V, include the 5280 rows
   in both horizontal blocks, and retain (u,0) from the span of
   (U,V). Then u vanishes on the solution for every x U+y V with
   x nonzero. Each logged pair is G deficit and remaining upper
   multiplicity after incoming subtraction. All vanish. Thus every
   such addition restores G on K. [Separate modular subkernel
   screen](jg5280.log) is not needed for this implication.
2. [Joint test](slopes36960/src/bin/jplus.rs): on each of the nine
   positions use the deterministic lifted J columns in the same
   order and contract first with an integer basis of the stored
   5280 kernel. Test the strings, J, and remaining G rank there.
   Read 5 row0 + row1 for 36960, and the pure D constraints (0,d)
   from (row0+8 row1,row1) for 4224. The first two complete weights
   are [here](jplus_first.log); conversion to fixed width overflowed
   on the next input. Only the seven remaining weights were taken
   [here](jplus_tail.log), using arbitrary precision. The current
   reader uses arbitrary precision throughout; argument next selects
   the tail. No incomplete weight was admitted.
   * At 5:1 **all nine** G deficits vanish. This is a new test,
     not an extension of the adjoint lower bound of J369. For the
     other 36960 lines use J369 directly.
   * A nonzero D component leaves at most 40000 in G(K). That
     position already occurs in the 18-position G + 5280 upper
     support. Hence the **union** still has strictly negative costs
     under the first separator in [g_check](g_check.log), regardless
     of multiplicities. The pure C endpoint restores G by
     [CARTAN-THREE](CARTAN-THREE.md).
3. All other types are already covered above, are Cartan detectors,
   are 137280, or repeat existing rows. Equality of generic kernels
   gives equality over the germ by saturation.

This concerns the free discarded image of this class of homogeneous
strict maps, not all gauge presentations or strict off-shell
irreducibility. No physical test was run.
