# Finite generator-level supersymmetry comparison homotopies

Status: analytic consequence of the bound finite contraction. The new
small curved-complex benchmark is a separate coefficient check, not an
11D expansion or a printed-source convention certificate.

Use B, delta=k-t+D, I, pi and H from the finite Koszul comparison note,
with its augmentation and ghost-shift convention. Thus

  delta I=I d,  pi I=1,  delta H+H delta=1-I pi,
  I=sum_(j=0)^32 (-h V)^j i,  H=sum_(j=0)^32 (-h V)^j h.

For each spinor charge alpha introduce the odd operator on B

  qhat_alpha = partial_theta_alpha
               + sum_(beta,v) (C Gamma^v)_(alpha,beta) theta_beta p_v.

The symmetric gamma bilinears imply {delta,qhat_alpha}=0 and
{qhat_alpha,qhat_beta}=2(C Gamma^v)_(alpha,beta) p_v. The D term
anticommutes with qhat by the super tensor sign. The k and -t terms
cancel in the first anticommutator. No pure-spinor constraint or momentum
localization is required for these identities on B.

## Transferred component charge and its sign

Define qC_alpha=pi qhat_alpha I. Only the theta-linear, lambda-constant
term of I can survive this projection. In -h V i that term is
-theta_alpha S q_alpha, because the linear lambda coefficient of D is
S q_alpha. Quadratic H terms retain a lambda, the t contribution is
killed by symmetry, and higher inclusion terms have at least two thetas.
Consequently

  qC_alpha = -S q_alpha.

This is an odd chain map: d qC_alpha+qC_alpha d=0. Do not replace it with
an unsigned q_alpha on every component-complex degree. On C3 the sign
-S equals +1; on C2 it equals -1. The relation to a convention for physical
component variations also requires their Grassmann parameter ordering.

## Explicit finite comparison homotopy

Set L_alpha=H qhat_alpha I. Apply the contraction identity to qhat_alpha I:

  qhat_alpha I-I qC_alpha
    = (delta H+H delta) qhat_alpha I
    = delta L_alpha-L_alpha d.

The minus sign follows from delta qhat_alpha=-qhat_alpha delta.
This gives an explicit polynomial differential circuit for each of the
32 generator-level comparison homotopies. Every constituent series has
at most 33 terms. Its finiteness follows from theta degree, not an
empirical grade cutoff. No inverse momentum enters.

In the degree-zero augmentation convention of the prior comparison,
qhat intertwines with the target supercharge qsrc. Let

  Phi=epsilon I,  J_alpha=epsilon H qhat_alpha I.

Then the same calculation gives

  qsrc_alpha Phi-Phi qC_alpha = Q J_alpha-J_alpha d.

This is the required homotopy form of equivariance for the underlying
local complexes. It does not say the chosen gauge representatives are
strictly equal or that their printed component phases have already joined.
An alternative overall ghost shift must transport the signs consistently.

## Bounded benchmark

Use two lambda and theta variables, two formal momenta, and
E=Exterior(eta_1,eta_2,zeta_1,zeta_2). Put

 d=sum p_i eta_i wedge,
 D=d+sum lambda_i partial_zeta_i+lambda_i^2 partial_eta_i,
 t=sum lambda_i theta_i p_i.

Then D^2=sum lambda_i^2 p_i, and qC_i=-partial_zeta_i is nonzero.
Its translation algebra holds only up to a d-homotopy, so this example
exercises more than strict Clifford matrices or a zero transferred charge.
The benchmark constructs I and H by their finite series, verifies delta I,
delta squared, both transferred charges, both nonzero L_i, the signed
comparison homotopies and the target supercharge algebra. Wrong charge
and wrong homotopy signs are required to fail. All arithmetic is on GPU.

## Remaining gates

These are explicit circuits and an analytic identity using the certified
contraction, not a full coefficient replay of all 32 11D homotopies.
Higher multi-supercharge coherence, normalized printed-source conventions,
interaction transport, scalar-U decomposition and off-shell closure remain
separate. The finite unary circuits must not be relabeled as a finite
all-arity equivariant resolution or an irreducibility theorem.
