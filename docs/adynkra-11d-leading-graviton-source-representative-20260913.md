# Exact leading graviton source representative

Status: both leading descent and free-exterior circuit checks have passed
all four GPU validation modes, and have been retrieved and verified. This
note identifies the leading source polynomial in our fixed normalization.
The comparison with the published source conventions remains open.

## Exact tensor identities, including trace components

Use eta=diag(-1,1,...,1), symmetric metric components h_ab, and increasing
form coordinates. Put

    f^a=lambda C Gamma^a lambda,
    u^(ab)=lambda C Gamma^(ab) lambda.

The new producer identifies the following raw arrays on every coefficient:

    H2_(r,xi_c) = -4320 eta_r u^(rc),
    HB_(xi_r,h) = -72 h_(rc) f^c,
    HB_(Lambda_rs,h) = -54 [eta_r u^(rc) h_(cs)
                            -eta_s u^(sc) h_(cr)].

The potential independent trace tensors have coefficient zero. This was
checked on all66 metric coordinates, not only transverse-traceless states.
The coefficient counts are63888,383328,1916640, totaling2363856.
Wrong-sign controls have1824,2288,18240 nonzero residuals respectively.

Fitting uses exact integer Gram equations on device, followed by a fresh
coefficient-by-coefficient residual check. It is not a floating-point fit.
The previous bound gives |HB|<=108; the tensor entries have magnitude<=4.
The resulting integer Gram products and determinants fit signed64-bit
arithmetic, and the reduced fit coefficients are -4320,-72,-54.

The physical D0 normalization already bound in the curved complex gives

    d1 = f,
    d2_(r,xi_c) = eta_r u^(rc),
    d2_(r,Lambda_ab) = f^a delta_(r,b)-f^b delta_(r,a),
    d3_(xi_r,h) = (1/2) h_(rc) f^c,
    d3_(Lambda_rs,h) = (1/2)[eta_r u^(rc) h_(cs)
                             -eta_s u^(sc) h_(cr)].

No new normalization of the component fields has been introduced.

## Finite Koszul circuit fixes the source coefficient

Write b=theta partial_lambda and use the already bound inclusion
I=sum(-h_K D0)^j at p=0, with h_K=b/(lambda degree+theta degree).
The graviton reaches F0 in exactly three quadratic-resolution steps.
Their Euler denominators are2,4,6. Since bI=0, only differentiating the
next D0 coefficient contributes at each step. Super tensor signs give

    Phi(h) = (1/48) (b d1)(b d2)(b d3) h.

Let

    v^a=lambda C Gamma^a theta,
    w^(ab)=lambda C Gamma^(ab) theta.

Polarization replaces b(f),b(u) with2v,2w, so

    Phi(h) = (1/6) d1(v) d2(v,w) d3(v,w) h.

Each v and w is odd. For

    T(h)=sum_(r,c,d) eta_r v^r v^d w^(rc) h_(cd),

the xi intermediate channel contributes -(1/2)T, and the two-form channel
contributes -T before the final factor1/6. Consequently

    Phi(h)|_(lambda^3 theta^3) = -(1/4) T(h).

The separate circuit producer checks the stronger identity in a free
exterior algebra on eleven v variables and fifty-five w variables. There
are199650 coefficients, indexed by66 metric components,55 v-pairs and55
w labels. It computes the intermediate maps explicitly and tests
12Phi=-3T. It records1100 nonzero coefficients and1100 deliberately
wrong-factor controls. This does not require
assuming additional Fierz relations among the bilinears.

Together with the already bound three-form formula, the leading bosonic
source in our normalization is

    Phi(h,A) = -(1/4) T(h)
               -(1/6) sum_(a,b,c) v^a v^b v^c A_(abc)
               + higher-theta/momentum terms.

The second term is equivalently -sum_(a<b<c) v^a v^b v^c A_(abc).
The bosonic leading result is not an expansion of the fermion, antifield,
or interaction terms.

## Published comparison: a genuine remaining convention gate

Ben-Shahar and Guillen, https://arxiv.org/pdf/2305.19898 , eq4.30 gives the
same two tensor shapes with displayed coefficients -3/8 for the graviton
polarization epsilon and -1/8 for the full-index three-form c term.
This does not yet establish the normalized comparison.

In particular:

- Their h_A^B is defined using the vielbein perturbation near eq3.5, while
  h_ab here is the symmetric metric coordinate of the component complex.
- Their theta-zero h_ab=-epsilon_ab and h_a^alpha=-Psi_a^alpha in eq4.11
  must be retained, including signs, when comparing physical fields.
- AppendixA raises/lowers the right-most gamma spinor index. EqA.18 puts
  charge conjugation to the right in the two-form bilinear. Our producer
  uses C Gamma on the left. Rank-dependent signs/phases must be joined,
  not inferred from the matching Lorentz tensor shape.
- Their superfields obey on-shell equations and Harnad-Shnider-like gauge
  conditions. Our full component/source circuit includes gauge and equation
  sectors and is not simply their on-shell gauge representative.

Thus no universal source rescaling, physical coupling normalization, or
published-source equality is asserted by this note. The next bounded task
is to fix the charge, field and supersymmetry convention map, then test a
selected higher-theta derivative term. Do not begin a nonlinear claim by
silently identifying these differently normalized source representatives.
