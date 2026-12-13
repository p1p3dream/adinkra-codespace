# First literal primal quartic coefficient

This reads one complete exterior-mask slice of A2=-2 pi Phi_field,3(p)a
from the archived 1386-component comparison, not from an on-shell
transferred operator. The frozen dual is not rerun. The input in the
reduced frame is p=-e0 and a=(e1+e6) wedge (e2+e7) wedge (e3+e8).
In the component frame the input is p0=i, the remaining momentum
coordinates zero, and the positively ordered triple (1,3,5), column 120.

The Gaussian-rational frame in primal-frame.json intertwines all eleven
Clifford matrices. Its raw spin change S satisfies
S^T C_component S=-16 C_reduced. Thus the raw change is rescaled by
(-16)^(-1/2) on both lambda and theta. The combined weight at lambda^3
theta^9 is 16^(-6), independent of the square-root sheet. The contracted
momentum bilinear, including the sign p=-e0, was checked in all 256 graph
entries against the frozen t, before the common -16 rescaling. The
archived kinetic column has raw diagonal -1 at p0^2 and no other entry;
p0=i and the physical factor -1/2 give eta=-1/2.

For the circuit, the t terms drop by h_raw t h_raw=0 and h_raw t i=0.
The d summand cancels exactly. To reach C0 from C3 requires three
backward charge-quadratic arrows; a surviving cubic field word has six
linear arrows, three FB and three BF. H2 and H3 are the last two arrows.
The constant C3/C2 charge signs are -/+ respectively. All H coefficients
include the minus from D; differentiating the quadratic H cancels its
factor of 1/2. The Gaussian-integer exterior contraction uses increasing
theta masks and left wedge. Every h_raw output is h_raw-closed, so each
step differentiates the incoming block coefficient only. The sum of the
nine inclusion and tensor-sign exponents is odd. For the first H at
step a, the Euler-denominator product is 12!/(a*9*11). The full
comparison normalizations use 216, 2160 and 23760 on the three H blocks
and 6 on each FB block. All 5,808 H3 pair entries were checked against the
literal component bilinear. The exact integer contraction was done with
GMP and the final normal form over Q.

The slice for theta mask 65160 has 102 nonzero unreduced cubic monomials
and 14 nonzero reduced coordinates, all real. In particular the
coefficient of x(16)^3 on this exterior mask is nonzero and is stored
as the first exact numerator/denominator in A2-mask-65160.json. Its
residue is 16282 mod 65521. A separate evaluation implemented the
individual Euler denominators and the tensor signs at every stage and
matched the contracted polynomial evaluation at x=(1,...,16) with
residue 54302, before normal-form reduction.

This is not a complete A2 expansion or either global trace. The common
Spin-equivariant base is still required: a single w1,w2_base solving
the order-one and order-two equations on all shared polynomial channels,
with the fixed input and a shared lower branch, not an arbitrary
one-ray primitive. No representative for the common w2_base is supplied
by the archived vanishing ranks. Later use L=w2_base-A2 and keep changes
of the lower solution projected onto the cubic-compatible family before
taking a quartic trace. No scalar, cohomology, or irreducibility claim.

## Artifact SHA-256

```
d3d804da946f41707fe9d3bcd1dc19123a4b04c1d7248e0b4cbfa49a30acfaff  primal-frame.json
8847334b0c10ce628a45c2b923ceb8e87803ff1c97464504fcbf0b249446dbfd  frame.py
426883c0b16417e69e4f6c20fba495c229e0237eae15f3c49c98c96fffb708ef  blocks-bind.json
249ba8fda238cdfd999940a418dfd99e31e1d5791b45997240961be45c362042  blocks.py
6b68890d21a6d1fc675e417f7a168429f58a46fbe038b3fa7f6c0735b5400a25  blocks.bin
436aae62c298102719e893db93acb00f45bbd6f3eab45fd0fb85e9f74721c561  coefficient_gmp.cc
5f4657ea0cf8ac3a7be32a7b8fa5b24ecc380b90c9c0a924cd6300538a897fd6  raw-mask-65160.txt
009f9ac5b17b841fc440e31410e9eed3d841df95bfe6de9db4ccb8447728f85d  normal_cubic.py
66cf7b1b4dfaa21ac9675888b963f614c6554b8675b19e7c84209266013ffb3b  normal_cubic.json
adf97a9f4cf74a9ee0e03e1c3375fe1c77f72fc4c50c28a49585893e01fc45a9  reduce_A2.py
c16074d0639d2c9c92085ab8b080f217a9216adbe74fa7542405035970992c58  A2-mask-65160.json
c1df9001f3173545cadb7c3254087252e9f47588e5b3ea830359884f57058090  word_control.py
```
