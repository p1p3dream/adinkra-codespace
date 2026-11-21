# Four-form tensor-basis contract

Input is Exterior^4(V), not an arbitrary potential first jet. Construct
Spin(11)-equivariant tensors at lambda^3 theta^5 (target) and lambda^2
theta^6 (gauge), including their pure-spinor ideal subspaces.

Five antisymmetric tensor vertices: four spinor bilinears and one four-form.
Distribute the four field slots among the first four vertices in all 35
weak compositions. Enumerate compatible metric-contraction multigraphs.
The coefficient includes factorials for all parallel edges, including the
four-form edges. Include permutation parity at all five vertices. The
metric sign uses the number of timelike contractions and the covariant
four-form input. There is no extra universal factor of 24.

Use independent explicit theta partition tables from the previously
validated catalog: 90 ordered pair partitions for the gauge source and
30 single-plus-two-pair partitions for the target. Include all distinct
lambda allocations, lambda-pair multiplicity and theta-pair multiplicity.
Do not reuse the optimization-sensitive serial partition decoder.

Expected ambient/ideal ranks: target 32/11, gauge 10/1, from the sealed
character inventory. A nonzero exact modular minor proves independence
over Q; matching the character upper bound proves completeness. The minor
and inverse must pass both multiplication orders. Elimination tail checks
are diagnostic. No differential rank or global comparison is implied.

Export graphs, samples, compact coefficient residues, signed raw coefficients,
minor and inverse. Guard signed coefficients below 1e16. No scientific
coefficient or rank arithmetic runs on the CPU. Host work covers compilation,
locking, IO and hashing. All four sanitizer/normal/replay modes must agree.
Retrieve large payloads only after checked hard-link deduplication.
