# A literal test separating the two incoming complexes

Work at p=0 on the reference ambient complex N. The action of each
charge is contraction on theta, up to the common term sign. At pure-spinor
degree two the parameter Tor₁ is Koszul homology of
Γ⊗Λ(theta), with differential λ·∂θ. Write S for the commuting λ
polynomials. For the [graded minimal S-resolution of Γ](../../../../adynkra-11d-pure-spinor-finite-comparison-20260912.md)
the degree-4 generators at homological index 2 are V + Λ²V;
the degree-5 generators at index 3 are Σ. Their theta degrees are
respectively two and three. The 55 consist of the pairwise Koszul
relations of the eleven independent quadrics: they are independent
and there is no lower degree at index 2.

**Why the linear strand measures the charge.** Resolve both factors
of Γ derived-tensor k by the minimal resolution F and the ordinary
Koszul resolution on λ. On F⊗Koszul use total differential
d_F + (-1)^i d_K in F degree i. Signed contraction (-1)^i ∂θ acts,
and projection onto Γ⊗Koszul induces ordinary contraction. The other
projection is to F⊗k. Lift a generator x of F_i to a total cycle
starting with x⊗1. Its next piece y in bidegree (i-1,1) obeys
d_K y = (-1)^i d_F x. Hence after signed contraction and projection
its image is minus the corresponding linear coefficient of d_F x
modulo (λ). Further pieces cannot contribute. This computation uses
the Koszul augmentation and positive-degree exactness in the free
columns, not a strict transfer of a spacetime symmetry to components.
A term suspension can change the overall sign, not vanishing.

**The 55 projection is nonzero.** Otherwise the degree-5 generators
map only to the V relations. Their linear coefficient is nonzero by
minimality and exactness (no constant generator can be a boundary);
by multiplicity one it is the map from a spinor into V obtained by
pairing with gamma(v)λ. At a generic λ this map onto V has rank 11:
in the five-mode exterior model take λ = vacuum + top. The ten
creation/annihilation images have independent degrees one and four,
and the parity image has degrees zero and five. The spin pairing is
invertible. Thus composition zero with the next differential forces
that differential's entire V block to vanish generically, hence as
a polynomial. This contradicts its independent minimal generators.
So the canonical charge from the gauge spinor into the gauge 55
does not vanish. The chosen λ here tests a polynomial matrix over S;
it is **not** required to be a point of the constrained variety.

In the split alternative the form and metric/spinor summands are
separate H modules. By their underlying T presentations in [the
classification](README.md), one supplies the 55 and the other the
32 and 11 in Tor₁. The same arrow is therefore zero. This tests
the literal parameter action, not just its character.
