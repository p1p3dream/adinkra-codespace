# Exact fourteen-scalar invariant basis prerequisite

This is a completed prerequisite for an image-fiber equation-kernel/SOCLE
question. It is not a completed socle test and does not reopen the already
excluded direct physical quotient of the full regular image carrier.

## Pinned physical sixteen-spinor join

The executable reads the existing physical Gamma payload and null radical
inclusion n and selector. It constructs

    gamma_i = selector Gamma_(i+2) n,
    T = selector (Gamma_0+Gamma_1) E_active,

where E_active selects physical charge indices0 through15. The new exact
checks give symmetric Cl9 gamma_i, T^T T=4I, nT=slash(p)E_active, and all36
bivector intertwining equations. Thus T/2 is the pinned Euclidean isometry.
No canonical null120 split-metric charge map or256-dimensional Clifford
intertwiner is silently inferred from this16-dimensional join.

## Exact invariant tensors and normalization

The frozen contract lists all14 ordered formulas. The implementation uses
18 times the orthogonal tracefree symmetric projector on81 ordered tensor
coordinates and9 times the orthogonal gamma-traceless projector on144
vector-spinor coordinates. The three-form basis consists of sorted triples.
Fresh exact symmetry/idempotence and trace checks give projector ranks44
and128. These are redundant coordinates, not an assertion that the saved
physical128 independent representatives have Euclidean GramI.

The six representative typed patterns have the following exact results.

| Pattern | Squared norm | Nonzero coefficients | Maximum absolute coefficient |
|---|---:|---:|---:|
| hhh | 3782915136 | 8649 | 4032 |
| hAA | 1197504 | 3780 | 24 |
| AAA | 78382080 | 1680 | 216 |
| h psi psi | 1163973888 | 46224 | 1008 |
| A psi gamma psi | 33312384 | 108864 | 51 |
| A psi gamma3 psi | 2257403904 | 108864 | 396 |

The mixed last-two inner product is -82301184. The determinant of that
EXACT integer2-by2 Gram block is326363140 modulo1000000007, hence is nonzero
in characteristic zero. All other placements have disjoint typed support.
There are five BBB scalar patterns and three BFF placements, each with one
h channel and two A channels. Therefore these tensors are14 independent
invariants. Completeness uses the pinned prior Spin10 Fock inventory
restricted to Spin9, equivalently the multiplicity count in the contract.
The full character decomposition is bound, not independently recomputed by
this coefficient gate.

These are invariant trilinear forms, identified with the ordered ambient
module S_a* tensor S_r tensor S_r* by the invariant factorwise forms. Graded
factor permutations retain their Koszul signs. This defines the span and
normalization before any choice of canonical Clifford basis; it does not
supply that missing basis map or its dual automatically.

## Independent covariance and nonzero controls

For every stored coefficient of every representative pattern, independent
sparse coordinate gathers apply all36 Spin9 generators. The vector
convention is J_ij=E_ij-E_ji. The check uses2J on vectors/tensors and
Gamma_i Gamma_j on spinors. The six exact covariance check counts are

    19131876,20575296,21337344,60466176,62705664,62705664.

Every residual is zero. Deleting one nonzero hAA coefficient causes a
covariance residual, so the checker detects a broken tensor. The signed
Clifford, projector, slash-join and all36 join checks also pass. Coefficient
bounds in the frozen contract imply signed i64 safety for every norm and
mixed sum; no floating arithmetic or overflowing integer determinant is
used. The modular determinant is only an independence witness for the
exported exact integer Gram, not a replacement for exact covariance.

## Artifact and validation scope

Producer: cuda/image_sheaf_scalar14_basis_v1.cu.
Runner: scripts/run_image_sheaf_scalar14_basis_v1.py.
Receipt: results/image_sheaf_scalar14_basis_v1/validation_report.json.
Payload header SCAL14B1, followed by the explicitly declared Data, Result,
and six int32 coefficient arrays in producer order. Its complete SHA256 is
2fe9c1b0ffe43218139b0af78b07b4a1e9189d49b889150601f7077648a27a7c.

Memcheck, synccheck, normal and replay all passed with identical exact
payloads and reports. The normal run took about0.268 seconds wall time.
Host work was input/output, compilation, hashing and orchestration. The
coefficient, Gram, covariance and join arithmetic ran on the GPU.

Still false: Fock256/physical256 join, operator compression, image-lattice
construction, outgoing radical/rotation test, physical equation kernel,
and irreducibility. The next operator gate must bind the saved Q-right,
D-left Clifford convention, actual deformed radical wedge+s contraction,
and the canonical-to-physical charge and graded dual maps.
