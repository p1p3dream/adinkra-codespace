# First momentum-dependent bosonic source: bounded raw-arrow replay

The accompanying analytic note extracts the three possible first-momentum
paths of the finite inclusion and fixes every normalization. This producer
replays their actual 11D raw arrow arrays. It retains exact integral
lambda-monomial coefficients before evaluating the chosen pure-spinor point.
The stored seed lambda_0=1, lambda_1=i, i=24297 modulo 65521 is checked
against every pure-spinor quadric.

Version 1 used 512 diagnostic rows and passed, but only one right side
was nonzero. Version 2 keeps the operator unchanged and selects coefficients
from the independently known leading bosonic polynomial. For each of all
231 bosonic fields and all 11 momentum components, enumerate the factor
supports of t Phi_B^(0) at this point and select a nonzero coefficient when
one exists. There are 640 such channels and 1901 channels whose right side
vanishes identically at this point. One coefficient is checked per channel;
this is not all-theta or global-spinor coverage.

All 2541 closure residuals vanish. There are 16608 valid derivative/coefficient
queries and respectively 2565,2822,391 nonzero raw coefficients in the three
paths. The replay also checks all 28621824 field-FB entries and a maximum
FB column support of 11. A deliberately changed coefficient is detected in
2513 valid control rows. The control adds a unit contribution to an available
lambda_0^3 coefficient before the closure combination; its sign/weight is
nonzero, so this cannot be hidden by an originally vanishing residual.

All four stages pass. Normal execution took 0.359228s and replay 0.396991s.
Payload SHA256:
37aa5e5bdae888159b1775c78bca71fa15f7122a3d6660d492b21e64f826d110.
Both versions are bound, including the weaker successful initial sampling.
All coefficient arithmetic, support selection and residual evaluation run
on GPU. CPU work is compilation, I/O, scheduling and hashing.

This validates a first-momentum 11D circuit against its required closure
consequence at a certified pure-spinor point. The global analytic circuit
argument is separate. This is not yet a global coefficient comparison with
the paper's theta-five expression, nor an irreducibility theorem.
