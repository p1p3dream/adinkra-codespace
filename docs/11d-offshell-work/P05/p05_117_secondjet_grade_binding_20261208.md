# Maxwell second jet: grade binding to the 1386-component comparison

The operator here is the **1386-component equation-bearing curved lift**
`D(lambda,p)=d(p)+S q(lambda,p)-H(lambda)`, from
`docs/adynkra-11d-component-curved-lift-proof-20260912.md`, as bound by
`results/component_cyclic_curved_lift_v1/report.json`. Its ordinary component
ranks are (1,11,98,583,583,98,11,1). This is the D specified under Inputs in
`docs/adynkra-11d-finite-koszul-comparison-20260913.md`, whose actual inclusion
is Phi = epsilon sum_{j=0}^{32} (-h(D-d-t))^j i. It is **not** the separately
named D=d+A1+A2+A3+A4 on the on-shell physical resolution in
`adynkra-11d-complete-curved-resolution-proof-20260912.md`. Cubic/quartic charge
products used to check the 1386 identity are not extra terms of this D.

The resolution indexing F0 through F9 is the zero-momentum reordering of
those same 1386 components. In this indexing the archived nonzero blocks
have F-index shifts -1 at momentum degree zero (q and H), +1 at degree
one (the linear d arrows and momentum-linear FB blocks), and +3 at
degree two (the bosonic Euler block). This is the 2r-1 rule in the
finite-comparison degree gate. The d summand is cancelled in D-d-t;
counting its permitted shift as a check cannot create an extra term.
The t factor preserves F-index and raises theta by one on its own.

The ordinary three-form antifield is in F6 of internal degree 10. For a
word in the inclusion which survives epsilon onto F0, write a,b,c for the
numbers of D blocks of momentum degrees 0,1,2, and u for the number of t
factors. It must satisfy -a+b+3c=-6. Each h adds one theta and each t adds
one more, so the resulting theta degree is
`a+b+c+2u=6+2(b+2c+u)`. The expression in parentheses is momentum
degree inside Phi. This argument includes the full actual theta-degree
possibilities even if one leaves the t factors in the circuit instead of
using their separate vanishing identity. The ghost degree is four
(equivalently, the finite-comparison internal-degree rule gives lambda
degree 10-6=4). The linear-in-p part of Phi thus has pure bidegree
lambda^4 theta^8, if nonzero.

Substituting the input i_p v supplies exactly one further momentum power
and no spinor variables. The complete order-two comparison term is
therefore pi Phi_1(p)(i_p v) in lambda^4 theta^8, on the same block as
t(p)w1 for w1 in lambda^3 theta^7. A quadratic-in-p factor inside Phi
cannot enter before total order three. This binds the degree used for
the supplied second-order ranks; no calculation of those ranks or of
higher-order lifting is claimed here.
