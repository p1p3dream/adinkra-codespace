# Next reduction gate: gamma-contracted derivative of a vector parent

Status: proposed two-column coefficient test. No vector-constraint result
or running job is claimed by this contract.

## Class and inventory before computation

Take one vector-valued ordinary superfield U_a and the first-order spinor
constraint Gamma^a D U_a=0. This changes the parent representation rather
than increasing the scalar derivative order. No gauge quotient or
compensators are included in this first test.

At p=0 its degree16 arrow is the equivariant map

    V_11 tensor Exterior^16 S -> S tensor Exterior^15 S.

The multiplicity of the graviton65 in the domain is2. Indeed,
V tensor65=11+275+429, while U16 contains one11, one275 and no429.
This agrees with the vector-parent inventory in Gates-Hu-Mak Table3.
The target also has multiplicity2: S tensor65=320+1760, and U15 contains
one copy of each. These counts are published representation premises,
not a claim that the reduced differential has any particular rank.

## Reuse existing highest vectors, do not solve a huge new kernel

The committed U16 vector11 highest fixture and the already reverified
U16 graviton65 fixture suffice to propose two highest vectors:

1. V_highest tensor u_11,highest.
2. J(h_65,highest), where J=sum_a V_a tensor rho(Gamma^a) and rho denotes
   the induced degree-preserving exterior action on U16.

J is equivariant because the canonical gamma matrices form the vector
channel, already checked against all simple-root actions in the scalar
quartic gate. In the null gamma basis used by that gate,

    J=V_0 tensor rho(G_0)
      +2 sum_i [V_(+i) tensor rho(G_(-i))
                 +V_(-i) tensor rho(G_(+i))].

The factor2 is the inverse null-basis metric, since
{G_(+i),G_(-j)}=delta_ij and G_0^2=1.

Independence is not assumed: verify that G_(+1) acting on h_highest is
nonzero. It has weight3e1 in U16 and occupies the V_(-1) component of J,
which is absent from column1. If it vanishes, stop and construct a
replacement rather than silently claiming two independent columns.

## Actual leading differential and finite certificate

The differential sends

    v tensor(s_1 wedge ... wedge s_16)

into the signed sum of Gamma(v)s_i tensor the remaining15 factors.
Build its two full coefficient columns with exact integer GPU arithmetic.
No target Clebsch basis is needed: a nonzero2x2 minor in the ambient
S tensor Exterior^15 S proves rank2. If only rank1 or0 is found, retain
and verify the complete candidate span relation; individual column failure
is not enough.

Use GPU-generated canonical weight bases, the actual canonical gamma
normalization, fresh highest-vector checks for the vector11 fixture, and
explicit signed-32-bit accumulation bounds. Determine rank by exact
signed-64-bit2x2 minors, not a tolerance or a large dense Gram solve.

If rank2, both independent graviton copies are removed already at p=0,
excluding this specific vector-parent constraint as a construction with
undressed degree16 graviton data. If a combination survives, test its
momentum continuation and remaining field content next.

Neither outcome is an unrestricted vector-parent no-go or an irreducibility
theorem. Gauge identifications, other constraint channels, momentum-dependent
field embeddings and compensators remain separate construction classes.

Reference inventory: https://arxiv.org/pdf/2002.08502 , section4.3 and
Table3. This is a two-column leading test, not a new unbounded parent scan.
