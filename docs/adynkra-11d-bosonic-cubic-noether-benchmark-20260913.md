# Known three-form cubic interaction and four-form Noether benchmark

Status: component-sector benchmark, not a new interaction and not the full
supersymmetric cubic action. The calculation is independent of the still
open normalization join to the published pure-spinor source representative.

## Declared reference action and scope

Use the standard bosonic convention

    S = integral [R vol - (1/2) F wedge star F
                        - (1/6) A wedge F wedge F],  F=dA.

The reference action and its variation are stated in Xuwen Zhu,
https://arxiv.org/pdf/1507.02322 , section1.1, eqs2 and3. We use the action
convention, not that paper's particular geometric background or boundary
conditions. Overall gravitational coupling is not fixed by this benchmark.

The three-form gauge symmetry is delta A=dLambda. Assuming compactly
supported variations, or boundary conditions discarding total derivatives,

    delta integral A F F =3 integral delta A F F,
    delta_Lambda (A F F)=d(Lambda F F),
    E_A=d star F+(1/2)F wedge F=0.

The last sign is the declared action convention. This is a known nonlinear
three-form equation. It is not a new extension of Einstein's equations.

## Exact cubic coefficient benchmark

For three labeled potential modes A,B,C with momenta p,q,r and p+q+r=0,
the producer checks the cyclic sum

    V=A wedge(q wedge B) wedge(r wedge C)
      +B wedge(r wedge C) wedge(p wedge A)
      +C wedge(p wedge A) wedge(q wedge B).

This definition is explicit: the fully symmetrized six-term polarization
has an additional factor2, since the two four-form factors commute.
Do not identify the stored V with an action coefficient without the
appropriate polarization and -1/6 action factor.

There are92400 ordered disjoint(3,3,3) field-support partitions. The two
remaining indices carry the derivative one-forms. The producer tests all
four momentum monomial types pp,pq,qp,qq at those two distinct indices,
for369600 exact coefficient checks. All three cyclic terms agree after
r=-p-q; their sum is -3 times the reference A B C p q wedge coefficient.
A separately evaluated eleven-index permutation gives the reference sign.

The gauge Ward check replaces A by p wedge Lambda. It enumerates92400
ordered disjoint(2,3,3) field-support partitions. There are three remaining
indices and eight assignments of each index to p or q, giving739200 exact
cubic-momentum coefficient checks. Every coefficient vanishes.

If any field supports overlap, the exterior product is identically zero
before momentum substitution. The disjoint-support enumeration therefore
exhausts all potentially nonzero coefficients, rather than sampling them.
Repeated derivative indices likewise vanish by the exterior product.

Controls: changing the sign in momentum conservation spoils184800 vertex
coefficients. Treating the third momentum as independent produces92400
nonzero Ward controls. The latter tests the role of the conservation law;
simply replacing r by another combination of p and q would leave the
three-momentum wedge zero and would not be a valid Ward mutation control.

## Four-form stress divergence with the Bianchi term retained

Work at one point in a normal frame, eta=diag(-1,1,...,1). Let F_J be the
330 increasing-index four-form coordinates and G_(a,J)=nabla_a F_J be
independent first jets. No Bianchi identity is assumed for these inputs.
For increasing triples I define

    T_ab=sum_I eta_I F_(aI) F_(bI)
             -(1/2) eta_ab sum_J eta_J F_J^2,
    E_I=sum_a eta_a G_(a,aI),
    B=dF.

Antisymmetrized components are zero when indices repeat. The exact identity is

    nabla^a T_ab = sum_I eta_I F_(bI) E_I
                    -sum_J eta_J F_J B_(bJ).

The producer checks every coefficient in the independent variables
F_J G_(a,K), for b=0..10, J,K=0..329, a=0..10:
13176900 integer coefficient checks. Thus the equation is not verified only
on closed forms or on a favorable momentum slice. For F=dA the Bianchi
term vanishes, giving the required relation between stress divergence and
the three-form Euler equation.

Because this is tensorial and verified for arbitrary first jets in a
normal frame, the identity applies with covariant derivatives on a curved
background. That last step is an analytic tensorial argument, not a new
curved-background GPU simulation.

## Why the Chern-Simons term does not spoil stress compatibility

In eleven dimensions F wedge F wedge F is a twelve-form, hence zero.
Its contraction with any vector X gives

    0=i_X(F^3)=3 (i_X F) wedge F wedge F.

Thus the extra F wedge F contribution to the Euler equation contributes
no force term to the stress-divergence identity. This agrees with the
metric independence of A wedge F wedge F.

The producer separately checks all46200 ordered support configurations
that could make this contracted cubic polynomial nonzero. They consist
of two four-form factors sharing the contraction index and a third on the
remaining four indices. Other overlap patterns vanish before summation.
Dropping one of the two contributing contractions gives46200 nonzero
controls. This is an exact top-form identity, not an on-shell assumption.

## Join to the existing bosonic kinetic normalization

This component comparison does not require the open pure-spinor source
normalization. The already bound linear-equation join fixes

    E_new,h=-(1/4) M_h H,  E_new,A=-(1/2) M_A A_Maxwell,

where H=-2 G_linear, and the diagonal M_h includes the factor2 on symmetric
off-diagonal coordinates. In the reference action convention, variation
with respect to the covariant metric perturbation gives

    E_ref,h=-M_h G_linear=(1/2)M_h H,
    E_ref,A=M_A A_Maxwell.

Hence both blocks satisfy E_new=-(1/2)E_ref. This follows from the bound
full polynomial Hessian formulas and the standard first variation; no
field redefinition or momentum inverse is needed.

An explicit known bosonic nonlinear completion of those kinetic blocks
is therefore S_new,bos=-(1/2)S_ref,bos. In that normalization, the reference
Chern-Simons coefficient is+1/12, and the metric-three-form cubic term is
-(1/4) integral h^(ab) T_ab(F,F). The nonlinear bosonic equations are the
usual Einstein/four-form equations because the overall action factor is
nonzero.

The choice of the reference Chern-Simons coupling is an external known
supergravity input, not a value fixed by the linear kinetic calculation.
The isolated abelian three-form gauge identity would allow an arbitrary
coefficient. Full supersymmetric cubic matching is still needed to derive
its relative coupling within the complete component system.

This is an analytic action-normalization join, not a coefficient expansion
of every Einstein-Hilbert cubic term. It also does not identify the chosen
bosonic action with a transported interaction from the pure-spinor source.

## What this establishes and what it does not

This validates the known three-form cubic interaction, its abelian gauge
identity, and compatibility of its Euler equation with the four-form
stress tensor that sources Einstein's equation.

In the isolated three-form sector, the gauge transformations and their
reducibility are unchanged. Adding this field-only gauge-invariant term
to the standard free abelian BV action gives a consistent deformation:
the free BV bracket is the checked gauge variation, while the self-bracket
of the added field-only term is zero. This statement is restricted to
that gauge sector, not to the full supersymmetry/metric BV complex.

Not verified here: the complete Einstein-Hilbert cubic expansion, a full coefficient replay of the
metric-three-form vertex in the earlier binary coordinate normalization,
fermionic interactions,32-supercharge cubic closure, nonlinear auxiliary
fields, the source-to-component interaction transport, or irreducibility.
The next full-supergravity interaction test must include those missing
vertices and identities, not label this bosonic sector as complete11D
supersymmetry.
