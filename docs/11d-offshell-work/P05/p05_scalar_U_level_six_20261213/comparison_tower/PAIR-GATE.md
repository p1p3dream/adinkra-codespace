# Pair counts and a correction to the ungraded scalar argument

This note supersedes the first-scalar depth inference in
[TEN-GATE](TEN-GATE.md) and [RETURN330](RETURN330.md). Their conclusions
hold. In particular the earlier proof missed **1408 at exterior degree
three**. One cannot assume that an earlier scalar in the ungraded case
already has depth at least five. The graded argument in TEN-CASIMIR
did not use that inference.

## A size-independent test

Let A be the scalar functionals on the vertex module M. Project their
two-letter evaluations to either 165 or 330, and their three-letter
evaluations to 1408. Each of the three resulting maps from A into the
respective multiplicity space of M* is injective. Therefore

    mult(1) <= min(mult(165), mult(330), mult(1408)).

Indeed each kernel is stable under f0* since the two-letter invariant
commutes with all charges. A nonzero kernel would contain a nonzero
functional killed by f0*. Its leading form on the head is primitive,
as in TEN-CASIMIR. The complete list of possible (type, depth) is

    (1408,3), (4224,5), (4224,11), (1408,13).

Check [the primitive list](ten_primitive.log), including its first four
lines. The pair mean is 110+2(c-55k)/(k(k-1)), strictly between 96
and 112 in all four cases [integer check](ten_pairs.log). Both pair
types must occur, since the primitive exterior square is exactly their
sum. For triples the three larger depths need both 1408 and 3520;
at depth three the triple itself is 1408. This contradicts any of
the three proposed kernels. This argument does not suppose that a
nonprimitive functional has primitive leading form.

In particular 176 is impossible already by the pair counts 1,1 against
two scalars. At 165 the sole scalar is last, so its depth is at least
nine and the original argument from that point is unchanged.

## The missing ungraded case at 330

The two scalar depths l < k in RETURN330 exist, with k >= 9. Suppose
k-l > 2. Both leading forms are primitive: for the later one there is
no scalar two steps below. Both 165 and 330 therefore occur at each
of l-2 and k-2 in gr M. These exhaust their two copies. The two
spinors likewise occur at l-1 and k-1. These counts are checked by
[inverse branching](ten_pairs.rs).

Take a scalar representative a at depth l. All Q_s a belong to J^(k-1) M,
since they are spinors at depth at least l+1. Hence two-letter products
on a are in J^k M and have only scalar type: exterior square of the
charges is 1 + 165 + 330 and the nonscalars have been exhausted below k.
Another charge gives zero because there is no spinor left. Thus J³ a=0.

Now restrict to nine charges avoiding the pure cone, where M is free
over the exterior algebra by PURE-CHARGE §2. In a free module over this
algebra the annihilator of the third power of its augmentation ideal
is its seventh power times the module: any basis monomial of degree at
most six can be wedged with a disjoint triple, with no cancellation of
that coefficient. Thus l >= 7. The only earlier primitive depths left
are 11 and 13, and no later primitive depth exceeds either by more
than two. Contradiction.

So k-l=2. As k >= 9, the first scalar is at 11 or 13. The triple
transfer in RETURN330 now applies without any proviso: both copies
of 1408 are away from the head, forcing Y=4224 and (l,k)=(11,13).
The depth-two determinant contradicts this even without grading.
[CYCLE330](CYCLE330.md) is an independent argument for the 5-to-11
case, no longer needed. No old receipt is changed.
