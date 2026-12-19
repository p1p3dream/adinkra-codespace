# Hook 31000 source branches: validated receipt

Date: 2026-09-13

The little-group producer consumes the sealed degree-12 highest vector in
`constrained_scalar_hook31000_lift_v2`. It lowers and projects within that
source representation to construct nonzero Spin(10) highest vectors of
weights (2,2,0,0,0) and (2,0,0,0,0), in doubled coordinates.

All twenty positive little-group roots annihilate each resulting vector.
Independent short-root gathers check 1,045,792 entries; highest-vector tests
check 5,287,152 entries. Both branches are nonzero. All error counters vanish.
The two ambient weight spaces have dimensions 227,528 and 283,888.

Memcheck, synccheck, normal and replay modes pass with identical mathematical
reports and binary payloads. Their measured wall times were approximately
19.204, 2.409, 1.098 and 1.114 seconds respectively.

This verifies actual source vectors for the 45 and 10 branches used by the
abstract cubic hook contraction in the prior proof. Each branch was separately
normalized. Relative branch normalization, a complete field extraction map,
and a supersymmetry join have not been constructed. This is not an
irreducibility or off-shell closure certificate.
