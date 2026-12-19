# Thin exact compression and the three-outgoing-arrow commutant

Input the sealed complete104875 by5 11001 ambient wedge array. Perform exact
fraction-free row reduction on GPU, selecting actual pivot rows and replaying
ALL input rows against the final row space. Export the complete original-copy
kernel and verify each vector on every original ambient row. No normalized
external three-copy target basis is required: the row space determines the
kernel and hence the necessary endomorphism restriction.

Use the sealed W and C matrices and their complete three-dimensional kernels.
For each arrow A impose A X ker(A)=0, with X having25 entries. The11001 arrow
can be represented by its exact independent compressed rows. Construct all
constraint coefficients on GPU, compute their exact row rank and complete
nullspace, and replay every equation for every nullspace vector. Verify the
identity is admitted; change one actual identity coefficient and require a
nonzero equation residual. These kernel-preservation conditions define an
algebra by composition, so multiplication closure follows analytically.

No claim that zero common kernel makes the commutant scalar. In fact let
I=ker(W) intersection ker(C), dimension2. The certified11001 restriction is
injective on I. Choose a complement to I containing ker(11001), and project
onto I. This nontrivial projector preserves allthree kernels: W and C kill its
image, and it kills ker(11001). It therefore splits this three-arrow diagram,
but need not commute with missing incoming arrows, other channels or full Q.

Arithmetic: all normalized row/basis entries are checked <=2^50. Each
fraction-free reduction forms a difference of two products below2^100, hence
below2^101. Nullspace back substitution and full equation replay sum at most25
such products, below2^105. These use signed128 device arithmetic, followed by
exact gcd/content normalization and checked signed64 storage. No floating
point, modular rank inference, CPU linear algebra or unchecked products.

GPU memory is below16MiB beyond the compiler context: the existing five-column
array plus small matrices, no lowering/Clebsch reconstruction. Five complete
source-row selection passes and a complete final row-space replay establish
rank. Independent free-coordinate pivots establish each nullspace basis.
The25-variable commutant is exact only for these three outgoing channels.
