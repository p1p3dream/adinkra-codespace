# Generic 120-type quotient and preliminary metric gauge test

This is a quotient/image experiment after the direct-embedding obstruction,
not a completed supergravity prepotential construction.

Let A=Omega16(D)/256 be the previously normalized primitive scalar and
s=p^2. Define
E6=q^2 product_(m in {1,2,3,4,5,7,8})(q^2-m^2 s),
F120=E6(A+660s^4).

At unit nonnull momentum E6 vanishes except at q=+/-6, where its value is
87,178,291,200. On that combined 240-dimensional sector A^2=660^2 I.
The numerator A+660 I has trace158400 and satisfies Pnum^2=1320 Pnum.
Thus F120 has exact minimal-Clifford rank120. The full matrix square
check covers23,360 entries. The two q sectors are equivalent copies of
the irreducible Spin(10)120. The rank120 eigenspace is one irreducible
copy, so the generic image is simple under the complex super-little-group
algebra, with dimension65,536*120=7,864,320. This is not yet a local or
massless supergravity irreducibility statement.

The polynomial identity
F120^2 = C s^12 F120, C=1320*87,178,291,200,
follows from the verified unit-ray identity, covariance, homogeneity and
density. Hence the local polynomial operator G120=C s^12 I-F120 obeys
F120 G120=G120 F120=0. At nonnull momentum im G120=ker F120, so the
quotient by im G120 agrees there with im F120. No division by s is needed
to write these two operators. Exactness at null momentum is NOT asserted.
The resulting alternating complex is only a generic presentation, not a
proved finite prepotential gauge resolution.

## Metric reference images

Apply the rank120 image numerator to the bound graviton reference maps.
Independent integer product checks give nonzero-cell counts
[136,0,912] for h0,h5,h10, and modular ranks[28,0,120]. The h10 image
rank is exactly120 because the projector gives the matching upper bound.
The h0 rank28 is retained as a modular lower bound; the important fact
for this preflight is that the transverse graviton is not killed.

The mixed h5 image is exactly zero. Spin(10) covariance extends this to
all ten mixed longitudinal directions. This is only the transverse-vector
part of the metric gauge test. The source is traceless65, whereas the
metric has66 components. The trace embedding and the longitudinal-scalar
gauge direction still need to be constructed and normalized. Moreover
h10 is a 54+1 reference, not a pure stabilizer scalar; its rank cannot be
used as a trace-gauge test. See the explicit h10 clarification.

The image construction changes the zero-momentum leading-data condition:
F120 is a high-derivative field map. It therefore does not contradict the
direct undressed-embedding obstruction. A nonzero generic transverse image
could still fail to carry the desired physical null-cone cohomology.

## Validation and remaining requirements

All four modes pass, with payload
9f281f6f656dc1f82a46bd8d8627206322a272accbb36579817996fa64bf513e.
The field-image ranks use a block-rectangular modular elimination, with
source/target block layout checked explicitly. The exact rank120 assertion
instead follows independently from the rational projector identity and
trace; the raw field products are checked as integers before reduction.

Still required: the full trace-inclusive metric Ward identity, the physical
component convention join, null-momentum analysis, the gauge/prepotential
complex with the right physical cohomology, and its relation to the known
component action and supersymmetry. This preflight establishes none of
those by its generic rank alone.
