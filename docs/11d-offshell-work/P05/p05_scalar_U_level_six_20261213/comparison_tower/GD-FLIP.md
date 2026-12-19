# The same obstruction with 302016 instead of a G detector

In the [two-letter inventory](ORDER2.md), suppose the list includes
302016 and a 4224 row x:y with y-8x nonzero. Allow arbitrary further
rows factoring through G, in particular 137280 in its Cartan
presentation, and additional 4224 directions. Under the same
comparison assumptions, the image is **not free**. This does not
use generic injectivity of the one-flip projection, which is
[false](PENCIL.md).

The polynomial of [GD-HOOK](GD-HOOK.md) lies in I3, so it is killed
by G and D and all of these equations at every order. To use the
three-mask obstruction, it suffices to remove the B3 part of h
at theta 27 in (2,1) and the B3 part of z at 29 in (2,2). These
shapes use undoubled orthogonal weights.

Let J be the 302016 row. At zero J_0 factors through G_0. At the
extreme coefficient J_0 reads, up to a nonzero common factor,
contractions at masks 31 and 15 on the extreme cubic coefficient:
use the one-flip tensor and cycle identity in PENCIL, with the full
mask and its last one-flip. Thus the two bits must be occupied.
On B3 the following multiplicities and ranks hold:

| theta, shape | source | incoming B2 minus B1 plus B0 | rank G_0 | two-bit lower bound |
|---|---:|---:|---:|---:|
| 27, (2,1) | 5 | 4-1+0 | 2 | 2 |
| 29, (2,2) | 1 | 0-0+0 | 1 | 1 |

The alternating count uses exterior degrees t+1,t+2,t+3. Exactness
holds since the theta indices exceed 16. [Two-bit rows](gd_extend_flip.log):
on the first space masks 2281701311 and 2348810111 read (8,0)
and (-2,-2) in the last two columns, zero in the other three.
At 29 mask 2415919103 reads 1. Exterior deletion signs multiply
entire rows by units. The [alternate Weyl numerator check](gd_hook_weights.log)
recounts both spaces, the incoming terms, and verifies the two
minors on the integer inputs. Thus on precisely these two spaces
ker J_0 = ker G_0.

Since X is in I3, J_0 h = 0. Remove its B3 part by an incoming
boundary: choose an equivariant preimage on the hook and extend
the change to Y by projection onto that summand of H2 tensor V.
Subtract the full incoming differential, so Z changes as well.
This makes h pure I3. No other component of Y enters the equation
on W: for **any** first derivative T_1 its contribution there is

    (T_1(w)h - T_1(u)P h)/2.

In particular the J contribution vanishes, including the term on
X, hence J_0 z = 0. At theta 29 the B3 part of z is therefore zero.
For the 4224 equation divide by y-8x: it is D plus a Cartan row
by [anchor normalization](CARTAN-COORDINATES.md). All terms of
that Cartan row on X, h, z vanish. This gives exactly the impossible
two equations of GD-HOOK. There is no assumption that the other
first corrections are pure ideal or that a projected image of a
free image is free.

This argument does not cover an extra row that fails to annihilate
the polynomial. It makes no conclusion for the pure 4224 Cartan
line 1:8 with 302016 alone. The first setup of the symbol check
pointed at a theta-25 target rather than theta-27 source and failed
its dimension assertion; the corrected file uses separate theta-27
and theta-29 inputs in gd_hook_inputs/gdextend. No physical read was
involved.
