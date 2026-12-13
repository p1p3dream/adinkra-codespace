# Selected-side joint regular-lift lattice for the physical 330

**The generic search has dimension 30, not 2.** The inverse harmonic test below gives a specific first joint origin row in the raw ideal, but no selected membership decision until its 30-column interpolation map is supplied.

Let T=Lambda^4(V_11), L=the original constant ambient degree-four Cartan ideal coefficient representation (before momentum-dependent Morita/graph coordinates), A=Hom(T,L) with simultaneous Spin action, E_eta=the specific D_eta U_eta, R=Q[delta]_(delta), K=Q(delta). Only the even theta sector enters since the spin center is trivial on T and momentum. At the fixed non-null p_delta the stabilizer H is connected and T restricts to the absolutely irreducible 210 plus 120. Frobenius reciprocity on the homogeneous norm orbit identifies evaluation of an equivariant map with Hom_H(T,E_eta), and any such map induces the unique regular map on that generic orbit. After splitting, the archived two geometric summands are Cl spin tensor 560-minus and Cl spin tensor 560-plus. The exact D5 character check gives 8 copies of 210 and 7 copies of 120 in each for either Fock polarization, hence 16+14. Hom_H is a kernel of the simultaneous Lie operators, so commutes with extension of scalars in characteristic zero. There are 30 directions over K as well: descent exchanges geometric labels, it does not halve dimension. This proves sufficiency on the generic orbit, not origin regularity. The two degree-one pilots certify nonzero literal columns, not a 30-column frame.

## Inverse harmonic transport

Write s^2=-2 delta, v0=k+ell, n0=k-ell, B_s k=s^-1 k, B_s ell=s ell, and B_s=identity transversely. Then B_s(s v0)=p_delta and B_s(s n0)=n_delta. On A the action has integral boost weights and is independent of the sign of the spin lift. Let y be the one generic intertwiner at p_delta, and h(s)=B_s^-1 acting simultaneously on y, now valued in W=A^(Spin(10) fixing v0). In particular for the paired plane probes with the same transverse triple u,

    h_+(s)=s^-1 rho_L(B_s)^-1 y_+(delta),
    h_-(s)=s^-1 rho_L(B_s)^-1 y_-(delta).

The factor s^-1 concerns the input normalization. It must occur on both channels.

The norm shell at v0 has coordinate ring direct sum of harmonic H_n. Evaluation at v0 identifies Hom_G(H_n,A) with W_n, the H-fixed space in the H_n isotypic component of A. Thus W=direct sum W_n, with n<=10 by the sealed four-form edge bound and more finely n<=min(10,3+min(j,32-j)/2) at even theta degree j. Use the simultaneous quadratic Casimir C_A of A, which acts by lambda_n=n(n+9) on W_n. In particular this is not the 117 selector or a Casimir of L alone. The interpolation idempotents are

    Pi_n = product_{0<=m<=10, m!=n} (C_A-lambda_m)/(lambda_n-lambda_m)

restricted to W. Given one generic y, the exact origin lattice is

    s^-n Pi_n h(s) is regular in s for every n.

For a K-defined y the recovered terms descend automatically: h(-s)=B_-1^-1 h(s) under the simultaneous action, B_-1 v0=-v0, and B_-1 acts as (-1)^n on W_n. Hence s^-n Pi_n h has even s powers and gives arbitrary regular R coefficients in all populated harmonic copies. Conversely those coefficients give a regular harmonic covariant inducing y uniquely. No cutoff on invariant powers is imposed. A finite equivalent jet screen is: each negative reference power is zero, and for nonnegative d the coefficient h_d belongs to the sum of W_n with n<=d and n congruent to d mod 2. Test it with the annihilating polynomial product_(n allowed)(C_A-lambda_n) on W. No condition remains above the largest harmonic in the matching parity. Extending beyond a formal solution is harmless because the coefficients here are rational with invariant denominators, and can be cleared by a unit at delta=0 as in 2ff84d7d.

## First literal joint row

At reference order zero h_0 must be a constant Spin(11) intertwiner. Use H=k-up, ell-down, the generator with H k=k and H ell=-ell. It exchanges v0 wedge u and n0 wedge u, so

    H h_{-,0}=h_{+,0},    H h_{+,0}=h_{-,0}.

Taking a raw ambient coefficient of boost weight beta means taking the same weight in h and multiplying the corresponding trait coefficient by s^(beta-1). For beta=-1 the reference constant term is -1/2 times the trait delta^1 coefficient. Thus a concrete joint row is

    [delta^1] ell_{-1}(y_+ + y_-)=0.

Here ell_{-1} reads the theta_0 theta_7 coefficient in the original polynomial theta frame and evaluates radical-lambda-degree two at the genuine gravitational point lambda_*=e0+e7+e24+e31. In the original dual coordinates the weight is (4+j)/2-r-t with t radical thetas, so r=j=t=2 gives beta=-1. The literal gamma check fixes H_rad=+1/2 on spin labels using [H,Gamma(k)]=Gamma(k) and its opposite for ell; the variables in the functional are contragredient. The functional reads 8 on lambda24 lambda31 times the extra Cartan quadric (6,7) times theta0 theta7; all 33 bigraded vector-quadric evaluations vanish. It is therefore a genuine nonzero ideal read, with no Laurent Morita boost interpretation assumed. This equation is a necessary condition on unknown selected columns, not a computed residual.

On the regular lattice do not specialize the two inputs to their common null value. Recover b=(y_+-y_-)/(4 delta) and a=(y_++y_-)/2 first. The row above constrains a_{-1,1}, not b_{-1,0}. Impose the one normalized ordinary null class rho_u([delta^1](y_+-y_-)/4)=1 after enforcing the joint regular lattice. The prior ordinary R/(delta) computation then gives [F]=[Z], hence the ONE common regular wtilde, rather than two ray primitives.

## Precise finite interpolation still missing

Take a literal K frame of the 30-dimensional selected Hom_H and evaluate the two probe values together in L. For the 210 highest frames the plane vector n_delta wedge u is supplied by one known lowering; the 120 highest vector is p_delta wedge a transverse highest triple. The needed map sends each of these 30 columns to the forbidden Laurent coefficients [s^d]Pi_n B_s^-1 y for d<n and to the unreduced trait delta^0 and delta^1 probe coefficients carrying the divided difference/null read. It can equivalently use finite generic-shell orbital interpolation for the H_n, or the simultaneous C_A polynomials above, without constructing the whole ambient harmonic basis. The first scalar required from it is the explicit joint weight-minus-one row. Neither saved isolated pilot has the full two-sector frame or that Laurent/native interpolation.

This is a finite jet map, not an arbitrary truncation of the unknown coefficients. Choose a 30-row nonsingular minor of the literal paired frame matrix. Its inverse bounds the poles of candidate coordinates for regular probe values; a known common rescaling then makes the unknown coordinates d_j regular. If e is the smallest reference Laurent exponent of the rescaled frame and f the smallest trait exponent of its rescaled probe columns, choose N with 2N+e>9 and N+f>1. Then d_j mod delta^N retains all forbidden harmonic rows and the divided-difference read, and all higher invariant coefficient powers remain free. No such rank minor or bounds have yet been measured for the literal selected frame; the criterion does not fill them in with the two pilot pivots. No membership or obstruction is asserted.
