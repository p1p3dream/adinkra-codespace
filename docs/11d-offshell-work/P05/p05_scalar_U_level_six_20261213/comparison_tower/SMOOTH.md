# Independent reference calculation at the second charge

This checks the ordinary reference N only. It is not needed by the
[direct obstruction](NEUTRAL.md). Use z=empty plus first triple,
height the last-two half-sum. At zero momentum use the reference
theta-contraction model and the comparison premise of README.

For the Q_z differential on Tor_1 and W, [the literal row calculation](smooth.rs)
stacks the vector and commutator bilinears, and their products with
a symmetric or exterior gradient. In heights -2 through 2 the homologies
are (1,16,24,7,0) and (10,63,114,78,16). The parameter rank is 25,
including injectivity on the bottom eight spinors. The symbol rank
is 151, including injectivity on all sixteen bottom vector-spinors.
These [counts](smooth.log) are on the first charge step.

## The one nontrivial higher cancellation

Use symmetric bilinears b,c for the vector and two-form. Contract one
common vector index in every c b product. With l=lambda the commuting
spinor, the eleven polynomial identities c(l,l)b(l,l)=0 are
[checked coefficientwise](syzygy.log), with inverse metric mutation.
The same calculation gives rank two for c(z,z). Write d=l partial_theta,
and Q for z partial_theta. Modulo b(l,l) the degree-two representative

    v = c(l,theta)b(l,theta)

is d-closed by one polarization. Write
    3w = 5c(z,theta)b(l,theta)+c(l,theta)b(z,theta).

Then d w=Q v: the difference multiplied by three is the mixed
polarization 2c(l,theta)b(l,z)+2c(l,z)b(l,theta)+c(l,l)b(z,theta),
zero in the ring. A further evaluation gives

    Q w - 2c(z,z)b(l,theta) = d(c(z,theta)b(z,theta))

by the polarization in z,z,l,theta and b(z,z)=0. Thus the transgression
has nonzero rank two, into the vector of Tor_2. The b(l,theta)
classes are its independent Koszul generators. The v classes span
a vector by covariance and irreducibility: if zero in d-homology
they would transgress to zero, since Tor_2 has zero charge action.
For the 55 product cycles take an antisymmetric product of two
b(l,theta) components. Its contraction is d of the corresponding
antisymmetrization of b(z,theta)b(l,theta); the next contraction
is d-exact by b(z,z)=0 and the product rule. The spinor part of
Tor_1 has only height 1 survivors, too high to reach Tor_2 or Tor_3.
These formulas determine ranks independent of the term suspension.

The rank-two map runs from height -1 to +1. There are no other
positive-to-positive cancellations by height. After the index shifts
-(i+1), all remaining positive slots pair with index zero, giving

    H_z(N0) heights -4,-3,-2,-1: 4,21,24,7 (total 56).

The bottom consists of the scalar, the low vector doublet, and the
lowest two-form. At -3 there is no stabilizer invariant: the
middle vector seven has none, and the remaining height -1 parameter
tensors have a last-two doublet. At height -2 the symbol homology
has no invariant either. These give the tighter inputs to the
comparison version of the obstruction. The direct proof instead
allows the entire first Tor page with unknown arrows.
