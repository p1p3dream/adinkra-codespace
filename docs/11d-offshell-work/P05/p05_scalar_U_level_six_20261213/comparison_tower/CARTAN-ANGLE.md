# The Cartan quartic cannot appear late behind three channels

Let the charge filtration at zero have head 4224 alone, and the
first layer contain only types among 4290,17160,37752. Then there
is no 28314 anywhere in the fibre. This statement only uses the
exterior algebra and rotations.

As in [CYCLE330](CYCLE330.md) test a putative depth-r multiplication
onto 28314 against the highest cubic x and lowest quartic covector y.
The resulting alternating function of spinors determines the whole
map by density. Its nonzero coefficients have each bit present
(r+1)/2 times. Every mask has size at most three: the sum-of-weights
bound kills all larger masks one at a time. Thus r is odd and at
most 25 (there are 26 permitted masks). The simultaneous SL(5)
of x and y fixes the function.

[Elimination](ten_cartan_angle.rs) enumerates balanced sets and imposes
the four adjacent simple roots of SL(5). On coefficients these are
the transposes of the actions on the input wedge. Moving a bit by
one has sign + in its individual mask, followed by the outer wedge
reordering sign. For r=5,7,9,11,13,15 the column counts are respectively
12,70,165,181,85,12. The other odd lengths have none. Only r=11 has
any freedom left, of dimension at most two, by reduction modulo
1000000007 [log](ten_cartan_angle.log). No trace constraint is used.

## Two more equations

Use the fourfold split Casimir L of RETURN330 on the distinguished
first spinor and the cubic. The actual multiplication kills

    (L+82)(L+42)(L+10)

there, since the first layer contains only the three stated eigentypes.
The following recursion evaluates the polynomial without assuming an
extension of the restricted alternating function to an arbitrary tensor.

Write T(s;tail) for a test with x,y fixed. Its pullback under L is

    6(2|s|-5) T(s;tail)
      - sum_m c_m T evaluated with s raised by E_m
        and F_m acting by the product rule on all charge slots
        including that raised slot.

Here the sum ranges over singleton and pair bit sets; c=4,8 respectively.
In the exterior model E_i=creation_i times parity,
E_ij=creation_i creation_j (i<j), F the transpose.
Indeed the diagonal cross term is 8 times the dot product of the
weights. Positive roots kill x, and difference-root lowerings do too.
The short and long root coefficients are 8 times half the root
length squared; the displayed operators have coroot commutator.
In the surviving term E acts on s and F on x. Move F off x by
equivariance: it kills y, giving the minus sign and the product rule.
This works at every iteration since L intertwines, even though one
must now distinguish the first slot. The self term subtracts
4t+8 binom(t,2) for t=5-|s|. Do not truncate intermediate masks.

The sparse implementation propagates coefficients into arguments.
The [second implementation](ten_opposite.rs) uses the opposite
simple roots, generates degree eleven by its deficit of three
from eleven triples, and evaluates the product in the reverse order
by expanding on the actual arguments with the self term left in.
It retains the empty first mask and just these two lists of tail masks:

    11 13 14 15 19 20 21 22 25 26
     7 11 13 14 19 21 22 25 26 28

[Integer rows](ten_opposite.log) have 21 and 31 nonzeros. Modulo
65521 they take rank 179 to 180 to 181. Dropping one fails.
These full column ranks are lower bounds in characteristic zero
against exact upper bounds from the number of unknowns.
