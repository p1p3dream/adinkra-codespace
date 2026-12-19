# Two more height-16 spare tests and a fifth-layer obstruction

Use the strict assumptions and notation of [FREE-62807](FREE-62807.md).
Keep one scalar top, W1=2S and A_i=Alt^i S. The old W2 counts
on the five form types are (1,1,3,3,1), including the parent.
The W2 spaces M=X W1, N'=D W1* pair with radicals P,P', pure
second images. The spare spaces ker Y / P and ker X^t / P'
therefore pair perfectly, with one copy for each excess over
the old counts.

## Scalar and vector together

When W2 adds one vector and a scalars, 0<=a<=6, the spare vector
argument of FREE-62807 still gives raw13(Z)>=6. The only change
is at the final preimage after removing the Y component: the
projection to S at fixed q has dimension at most 9+a, still
less than 16. Thus [62941](ten_wall62941.log) is excluded.

## An extra three-form

Suppose W2 adds one G3 and any number of scalars. W3 cannot have
exactly (7,7,3) copies of (Z,W,V3) = (3111,3311,3331). This
rules out [62967](ten_wall62967.log) and [63154](ten_wall63154.log).

Take G3 spare images under X and D, reduced modulo the respective
pure A3. In these three channels the sums of reduced ranks are at
most one apiece:

* The composite Y X with both labels retained has rank at least
  (4,4,2), from the two borders of [SEVEN-THIRD](SEVEN-THIRD.md).
  Each border uses S times A2. The X M columns give Hom(S,P);
  the N' rows vanish on these and give the transposed bound.
* X ker Y lies in ker Y, and D ker X^t annihilates X W2.
  Thus the composite factors through the annihilator of the
  latter modulo the former. These two costs include the pure
  (1,1,0) each. The remaining space bounds the reduced ranks.

Each reduced kernel lifts to a literal zero by subtracting a
term on P or P'. Apply the differentiated mixed bracket on the
lifts as in [SPIN-SWAP](SPIN-SWAP.md): Y and X^t kill the input
spaces, and the other order vanishes on the literal kernels.
The remaining pairing descends since P,P' pair to zero against
the opposite spaces. The loops on S times G3 are nonzero on
Z,W,V3 by [PF-LOOP](PF-LOOP.md); so each channel is used by
exactly one side. Adjacent transfers Z-W and W-V3 are nonzero
by [ADJACENT-BLOCKS](ADJACENT-BLOCKS.md), so the same side
must miss all three. The scalar spares do not feed any of them.

On that side only S remains modulo A3, since S times G3 is
S+Z+W+V3. At a real compact unit q at least 84-16=68 dimensions
of a G3 section map into A3. Write X for the relevant lowering
operator on either side. These 68 dimensions inject into

    ker(X(q) on A3) / (q wedge A2).

Indeed, equality of X(q)v and X(q)p with p in the pure A2
would make v-p a boundary by the anisotropic derivative homotopy,
so v would already be in the first-layer image. This is impossible
for a nonzero spare. The pure maps through A3 are injective.
Only G4 can be lost in the pure fourth image by the four blade
tests cited in [FIFTH-WALL](FIFTH-WALL.md), since W2 has only
forms. Thus ordinary wedge by q embeds this quotient in

    G4 intersect (q wedge A3) inside A4.

The intersection has dimension at most the trace of the product
of the orthogonal projectors for the compact metric. On A4 the
second projector is exterior multiplication by q followed in
operator notation by contraction on its right, i.e. q wedge i_q.
Its trace against the first is a Spin(9)-invariant quadratic
in q, hence constant on real unit vectors by irreducibility.
Summing over an orthonormal basis gives 4 times dim G4 by
exterior degree. The constant is 4 times 126 divided by 16,
or 31.5, contradicting 68. No assertion of exactness at a
null label is needed.

## Fifth-layer prices

With only forms at 14 and spinor forms at 13, the actual W5
counts satisfy W>=23 and V4=3333>=10. The [tensor products](ten_profile62185.log)
give depths 1,2,3,4 of at least (3,7,7,4) for W and (1,3,3,2)
for V4. The first depth omits G4; on the dual fourth image G4
is present. D^5 adds one in each type in the annihilator of X W4:
both occur in A5, and their lowest first slices sit in
Alt4 S- times S+. Contracting the first factor spans the
irreducible eight S+, whereas the kernel of wedging with the
nonzero three-hole complement has dimension at most three.
This is the exterior proof of FIFTH-WALL. For W, recover one
more at depth one if the forward G4 is present or by the
E-detected depth-zero vector of FIFTH-WALL otherwise.
For raw conversion add raw13(Z,W,V3) to raw11(W) and
raw13(V3,V4) to raw11(V4), by the vector rule.

Finally, under the exact first three layers and G3,G4 counts
of FIFTH-WALL we also need **raw11(Z)>=10**. The Z argument
parallels W, but uses a separate projection:

1. At Z the depths are again 3,7,7,4. The forward fourth image
   misses G4 by saturation. Take mask 15 with first form axis 0
   and apply gamma wedge twice and three times to reach S times
   G3 and S times G4. The EC eigenvalues are 12 and 15.
   [Axis 1, mask 34944](ten_ez14.log) reads -480 for the E
   correction and -8 for the opposite contraction followed by D.
   The five-wedge reads -288 at mask 10944. See [reader](ten_ez14.rs).
   Thus there are 22 in X W4 and D^5 gives one in its annihilator.
2. If actual Z is at most 23, take the nonzero G3 covector z
   annihilating X W3 as in FIFTH-WALL (eight copies against
   at most seven). On the Z input in S times G3, D z must
   be proportional to D^5 of the top. Applying E* to that
   whole vector forces E* z=0 by the -8 reading; its only
   possible path is contraction to the pure dual G2.
3. The length-nine occupied test now uses V1 instead of V2.
   The G4 column is the fixed four-slot component of the
   length-thirteen top reading, not an arbitrary variable.
   [Source projection](ten_s91r.rs) gives [zero kernels](ten_s91r.log)
   on the 10 and 5 restricted columns. [Reverse elimination](ten_s91rev.rs)
   contracts first to degree one and removes the EC eigenvalue
   9 there, with [full ranks](ten_s91rev.log) at the other prime.
   Hence z=0, impossible. The V3-only exploratory test
   [leaves nullities](ten_s93.log) and is not used.

Thus actual Z is at least 24. The parent contribution is
2+4+6 from raw13(S,Z,W), plus two from Sym2 V times the
two height-15 spinors. [62987](ten_wall62987.log) has only
nine raw copies, hence fails.
