# Physical BV grading and formal-adjoint pairing for the linear curved lift

This is a finite sign proof using the already verified coefficient
transposes. It does not require another large transpose multiplication.
It concerns the free component theory and its global supersymmetry lift,
not nonlinear interactions or a source-complex equivalence.

## Ghost numbers and parities

On coordinate fields at component-complex position i, assign ghost number
3-i. The commuting supersymmetry ghost lambda has ghost number1 and even
parity; p represents a derivative and has ghost number0 and even parity.
The vector field associated with D=d+S q-H has ghost number1.

Coordinate parities and pairing signs are:

| Position and block | Coordinate parity | Ghost number | o_i |
| --- | --- | ---: | ---: |
| 0: scalar third-stage ghost | odd | 3 | -1 |
| 1: one-form second-stage ghost | even | 2 | +1 |
| 2: vector and two-form ghosts | odd | 1 | +1 |
| 2: spinor ghost | even | 1 | +1 |
| 3: graviton and three-form | even | 0 | -1 |
| 3: gravitino | odd | 0 | +1 |
| 4 through7: paired antifields | opposite to partner | -1 minus partner ghost number | -o_partner |

Pair each coordinate with its dual antifield at position7-i, using the
identity contraction between a representation and its dual. This includes
the appropriate spacetime density. Set Omega_(i,bar(i))=o_i and the reverse
entry to-o_i. This is a nondegenerate odd pairing of ghost degree-1 on
coordinates. Constant sign changes of antifield coordinates put it into
the conventional canonical BV form. No inverse momentum is involved.

Every nonzero block of d, q and H flips the listed parity. In the
zero-momentum resolution ordering F_i, the same parity is i+1 modulo2.
The total component space has693 even and693 odd coordinates.

## Formal adjoint and the finite sign test

Use compactly supported fields or boundary conditions allowing integration
by parts. Thus M^dagger(p)=M(-p)^T. In even/odd order, define the formal
supertranspose of an odd matrix by

    [[0,B],[C,0]]^(st,dagger) = [[0,C^dagger],[-B^dagger,0]].

The cyclicity condition is

    D^(st,dagger) Omega + Omega D = 0.

For a homogeneous momentum-degree-k block M from input i to output j,
this condition reduces entrywise to the following requirement on its
paired block:

    M_(bar(i),bar(j))
      = (-1)^(k+parity(i)+1) (o_j/o_i) M_(j,i)^T.

All paired blocks are already defined by coefficient transpose. Thus
only the scalar sign in this formula must be checked. Momentum reversal
is essential: its contribution is(-1)^k, not always+1.

| Primary block | k | Required paired coefficient ratio | Actual ratio in D |
| --- | ---: | ---: | ---: |
| scalar ghost -> one-form ghost, s | 1 | +1 | +1 |
| one-form ghost -> two-form ghost, r | 1 | +1 | +1 |
| bosonic gauge K | 1 | +1 | +1 |
| fermionic gauge K | 1 | +1 | +1 |
| bosonic Euler E_B | 2 | +1 | +1 |
| fermionic Euler E_F | 1 | +1 | +1 |
| constant Qg_BF | 0 | -1 | -1 |
| momentum-linear Qg_FB | 1 | -1 | -1 |
| constant Qf_BF | 0 | -1 | -1 |
| momentum-linear Qf_FB | 1 | -1 | -1 |
| bosonic field-to-ghost H | 0 | +1 | +1 |
| fermionic field-to-ghost H | 0 | +1 | +1 |
| H2 | 0 | +1 | +1 |
| H3 | 0 | +1 | +1 |
| central J | 0 | +1 | +1 |

The minus signs on the q blocks come from S_i=(-1)^i: paired positions
have opposite signs because i+(7-i)=7. The common minus sign multiplying
H appears on both paired arrows and therefore has ratio+1.

The self-paired Euler and J rows additionally require actual coefficient
symmetry. E_B and E_F symmetry were checked by the Euler producer, and
J symmetry by the reducibility producer. All other rows use the displayed
transpose definitions. Mixed momenta and mixed parities are separated in
the table; no single transpose convention is silently substituted for all
of them. The table therefore proves cyclicity for every coefficient of D.

## Quadratic action and interpretation

After putting the odd pairing into canonical even/odd coordinates (x,xi),
write D=[[0,B],[C,0]]. Cyclicity says C^dagger=C and B^dagger=-B. Both
conditions are necessary: xi are Grassmann odd, so their quadratic kinetic
operator must be formally antisymmetric, not symmetric.

The even, ghost-number-zero quadratic functional

    S_D = 1/2 integral (x^T C x + xi^T B xi)

then generates the odd linear vector field D, with the canonical
antibracket convention s(F)=(S_D,F). At lambda=0, D=d and d^2=0, so this
is a classical free BV action. Its physical Euler equations are the
already joined Einstein/Fierz-Pauli, three-form Maxwell and Rarita-Schwinger
symbols, together with the reducible gauge/antifield completion. The signs
above specify the coordinate identification, rather than assuming that
ordinary transpose already was the physical adjoint.

For unrestricted commuting lambda, D^2=w(lambda,p) I, a translation
operator, not zero. On the gravitational-spinor quotient where every
lambda C Gamma^v lambda vanishes, D is nilpotent and the corresponding
quadratic Hamiltonian satisfies the classical master equation. This last
statement is over the constrained ghost coefficient ring; it is not a
finite unconstrained off-shell auxiliary formulation.

No spacetime-dependent quasi-isomorphism to the original pure-spinor
superfield source has been constructed here. The zero-momentum comparison
is established by the separate curved-lift proof and explicit-resolution
seal. The remaining source comparison must preserve that zero-momentum
object and the cyclic pairing, rather than comparing only generic ranks.
