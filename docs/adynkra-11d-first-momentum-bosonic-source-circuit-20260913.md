# First momentum-dependent bosonic source circuit

Status: analytic path extraction from the finite inclusion. A bounded
raw-arrow replay is being prepared separately. This is not yet a comparison
to the printed theta-five source expansion.

For a bosonic field input B=(h,A), the leading term has lambda^3 theta^3.
The next term has lambda^3 theta^5 and one momentum. The inclusion uses
V=D-d-t. The t contribution vanishes by h t h=0 and h t i=0, while d has
already been subtracted. Therefore momentum in this term comes only from
one FB supercharge block. There are exactly three paths:

1. Field FB, field BF, d3, d2, d1.
2. Field FB, L, Qg, d2, d1.
3. d3, ghost FB, Qg, d2, d1.

The corresponding Euler denominator sequences, from input to output, are
(1,2,4,6,8), (1,3,4,6,8), and (2,3,4,6,8). There are three polarized
quadratic arrows on every path, hence a factor 8. The five-step super sign
is (-1)^(1+2+3+4+5)=-1. Physical field BF and FB each have a minus sign
inside D on C3; Qg and ghost FB have a plus sign on C2.
Consequently, in output-to-input factor order,

 Phi_B^(1) = -(1/48) d1 d2 d3 BF(theta) FB(theta,p)
             +(1/72) d1 d2 Qg(theta) L FB(theta,p)
             -(1/144) d1 d2 Qg(theta) QgFB(theta,p) d3.

Every displayed factor is odd in theta, so its order is part of the formula.
The bosonic d3 contains both metric and three-form input columns.

For integer raw-array replay put A=d1, B=d2, C=2d3, H4=-4L,
FB6=6FB and QgFB6=6QgFB. Then

 1728 Phi_B^(1) = -3 A B C BF(theta) FB6(theta,p)
                  - A B Qg(theta) H4 FB6(theta,p)
                  - A B Qg(theta) QgFB6(theta,p) C.

The A,B,C,H4 normalizations are the same entrywise-checked divisions used
in the sealed leading gravitino comparison. QgFB6 is the already certified
-3 Gamma^(p,c) map from vector ghosts into spinor ghosts; its two-form
input columns vanish. No new adjustable coefficients are introduced.

The finite chain-map identity implies, at first momentum order,

  k Phi_B^(1) = t Phi_B^(0) modulo the pure-spinor ideal.

The bosonic Euler map starts at momentum degree two, so it does not enter
this first-order equation. A selected pure-spinor-point coefficient replay
will check this consequence using the three raw paths and the independently
known leading bosonic formula. Such a replay is a diagnostic of the circuit,
not the justification for a global polynomial claim. The global argument
is the finite inclusion and exhaustive path grading stated above.
