# Leading three-form source representative in the certified convention

Status: exact constant descent coefficients passed all four GPU modes.
This identifies a leading source representative, not a nonlinear vertex
or the full momentum-dependent source expansion.

## Actual restricted differential

Let f^a=lambda C Gamma^a lambda, using exactly the translation coefficients
stored in the bosonic closure payload. On the scalar, one-form, two-form
and three-form directions of F0,F1,F2,F3, the zero-momentum differential
D0 restricts to contraction by f:

    D0 = i_f : Exterior^n(V) -> Exterior^(n-1)(V),  1<=n<=3.

No component outside this form subcomplex is produced. In particular,
the three-form-to-vector-ghost block of HB vanishes completely.

The GPU check compares every unordered quadratic charge pair and every
entry of the following arrays:

- H3_raw = -47520 f:5808 coefficients;
- H2_raw on two-form columns = -4320 i_f:319440 coefficients;
- HB_raw on three-form columns = -108 i_f:5749920 coefficients,
  including every vector-ghost row which must vanish.

The physical factors D0=-H3_raw/47520, -H2_raw/4320 and -HB_raw/108
therefore produce precisely i_f. Pair weights1 on the diagonal and2
off the diagonal occur on both sides and do not change the identity.
All6075168 comparisons passed. Wrong-sign controls have208,2080 and9360
nonzero coefficients respectively. Every replay payload has SHA256
473780537bc6afe69b0ce9f268dd24d32e30f4c167f006290373a0dc5721d8f6.

## Solve the finite comparison on this subcomplex

Write v^a=lambda C Gamma^a theta. For k=lambda partial_theta,

    k v^a=f^a,  h_raw v^a=0,

where h_raw=theta partial_lambda. The second identity follows from
symmetry of C Gamma^a and antisymmetry of theta_a theta_b.

Identify the form basis with odd symbols eta^a, followed by the odd outer
scalar parity shift. At p=0 the intermediate differential on this
subcomplex is k+f^a partial_eta^a. Thus each eta^a-v^a is closed. Products
of them remain closed, are killed by h_raw, and project back to the
corresponding eta monomial under pi. The normalized finite contraction
therefore identifies them with the inclusion I of the previous proof.

Applying epsilon sets eta=0, giving the explicit identities

    Phi(e_0)=1,
    Phi(e_a)=-v^a,
    Phi(e_(ab))=v^a v^b,
    Phi(e_(abc))=-v^a v^b v^c,  a<b<c.

These are polynomial representatives, not only equality of dimensions.
The quasi-isomorphism already proved ensures that the three-form classes
are nonzero in the relevant Koszul homology. In the independent ordered
three-form component convention the leading physical source term is

    Psi_A = -sum_(a<b<c) v^a v^b v^c A_(abc) + higher momentum terms.

If all antisymmetric indices are summed instead, include1/3!. Do not
lose that factor when comparing action conventions. This matches the
structure of the known C-field representative, with our explicit sign
and independent-component normalization. The primary expression is
Cederwall, equation(2.4), https://arxiv.org/pdf/1001.0112 .

## Boundary and next interaction gate

The higher-theta terms involving derivatives of A have not been expanded.
This check does not evaluate the non-minimal R^a operator, reproduce the
source cubic action, or establish its numerical Chern-Simons coupling.
It supplies a specific normalized input for that next comparison.

An interaction benchmark must distinguish:
- the component identity for A wedge dA wedge dA under three-form gauge;
- its extraction from the source cubic term;
- the metric and gravitino terms required by full supersymmetry.
Passing the first alone is not the full cubic supergravity benchmark.
