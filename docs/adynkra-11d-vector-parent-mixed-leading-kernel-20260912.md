# Exact mixed leading kernel and the redefinition gate

## Completed calculation

The first Cartan condition cuts the thirteen Y directions to five. Their
basis b1,...,b5 is recorded in the companion Y-Cartan-kernel document.
The four X copies are ordered:

    x1 = 20000 copy1
    x2 = 02000 copy1
    x3 = 02000 copy2
    x4 = 10100 copy1

A unique highest coupling (11001) in S tensor Y was constructed as a
thirteen-term PBW plan and verified in the natural tensor representation.
Applying that plan to all five surviving Y combinations and wedging the
free spinor produced five degree17 vector-parent highest vectors.
The four X images are their Cartan products with the highest spinor,
followed by the same exterior multiplication.

The joined matrix on [x1,x2,x3,x4,b1,b2,b3,b4,b5] has rank4 and kernel:

    b1
    10 x1 - 10 x4 - b2
    150 x2 + 1600 x3 - 750 x4 + b3
    25 x3 - b4
    1560 x1 - 2470 x4 - b5

All1101762 natural rows were checked against each of these five vectors.
The exact rank proof combines nonzero modular Gram minors with independent
primitive integer kernel vectors and full signed128 residual checks.
X source independence was separately certified by a padded Gram matrix.
The first-block result and this mixed result give total leading rank12
and kernel dimension5 in the original17-dimensional ansatz.

All four full validation modes agree. Final mixed payload SHA256:

    dff83fb614ab38061f17bb176f1b1abf9cd1be42b50bac37720a894cfab89233

The supporting files and all source/input bindings are verified locally.
No certificate suite has yet been added to the main84-suite sealed index.

## Normalization boundary

These are coordinates for [W_X,W_Y] in the explicitly constructed
Clebsch bases. They are not asserted to be the Cartesian coordinates in
7 Pi_(11001) D Y - Pi_(11001) D X.

For any nonzero constants a,b, multiplying all X columns by a and all Y
columns by b is an invertible change of domain coordinates. It preserves
rank, nullity and the first Y-only condition. Thus this numerical
normalization does not affect the five-dimensional count. Translating
the displayed kernel vectors to physical tensor conventions still
requires the explicit nonzero relative coefficient and index-pairing join.
The spinor tensor products here are multiplicity one, so a different
nonzero equivariant normalization is a scalar change, not a new channel.

No momentum-dependent identity or off-shell completion has been checked.
This is not scalar-superfield irreducibility and is not a theorem covering
constrained parents, arbitrary derivative degrees or all local sources.

## Why the next task is a quotient

Solving the two leading torsion constraints is not enough to identify a
physical deformation. Equation3.2 gives the vielbein redefinition
D_(alpha) deltaE_(beta)^a, which must be projected to the allowed torsion
sectors before taking the quotient. This is explicit in
[CGNT section3](https://arxiv.org/pdf/hep-th/0409107).

The gamma-traceless vector-spinor (10001) occurs six times in the
vector-valued degree15 source. This is an existing inventory result, not
a rank calculation. The gamma-trace spinor cannot contribute to X or Y
under one spinor derivative, since S tensor S has neither target channel.

Construct the six actual source maps. Their Y projection is a Cartan
coupling, since (10001)+(00001)=(10002). First test whether its image spans
the five Y survivors. This is a useful fast gate, but a full zero-quotient
claim also requires the X component, the correct relative normalization,
and a proof that the projected redefinition image lies in the Bianchi
kernel. Do not promote a matching dimension to exactness without those
maps or an explicit chain identity.
