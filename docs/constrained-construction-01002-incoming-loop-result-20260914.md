# Incoming arrows retain an exact 2+3 split

## Certified result

Seal: `7b6ac6d0337e5d2caf6e3da3d5695e29f1f0292c85b0e95fe8840aa765dfbadc`.
Result family: `results/constrained_construction_01002_incoming_loops_v1`.
All 39 direct input/artifact bindings agree locally with the remote seal.

The three outgoing arrows alone had a nine-dimensional endomorphism algebra. Adding their invariant incoming adjoints reduces it to exactly

    X = a diag(1,1,0,0,0) + b diag(0,0,1,1,1).

Thus the declared six-arrow exterior multiplicity diagram splits into source-copy groups {1,2} and {3,4,5}. It does NOT force a scalar commutant.

The explicit rank-two projector is P=diag(1,1,0,0,0). Its complement has rank three. Both are nontrivial, and their sum is the identity. The complete algebra is the product of two scalar algebras, so its only idempotents are 0, P, I-P, I.

The induced target projectors are, in the pinned bases:

- degree15 01001: [[0,0],[4,1]],
- degree13 01001: diag(1,0),
- degree15 11001, basis full-output columns (0,2,3): diag(1,0,0).

These formulas follow directly from the sealed outgoing matrices and source-kernel relations; the numerical receipt exports the source projector and certifies its complete six-arrow compatibility through the loop theorem. In particular the first target projector is not Euclidean symmetric, illustrating why the actual target Gram matters.

## Completeness and exact checks

- Seven Gram ranks: 5,2,2,3,2,2,3.
- Source Gram, after one common positive content removal: diag(2619,6416550,47600,122500,3060000).
- 1,093,696 full-coordinate C-pairing sign checks.
- 10,240 simple-Lie/C identities.
- The unrestricted 100x50 system has modular rank 48 over prime 2147483647.
- Two independent exact characteristic-zero kernel vectors satisfy all 200 full equations. Their independent modular rank is two.
- The opposing rank bounds prove rational nullity exactly two, independently of the 18-variable restriction.
- A literal perturbed identity witness produces seven nonzero full-system residuals.

All coefficient arithmetic ran on the GPU, including signed128 Gram reductions and fraction-free elimination. Host work was IO, orchestration and hash validation.

Normal: 0.246 s. Memcheck: 0.738 s. Synccheck: 0.342 s. Replay: 0.207 s. Both sanitizers report zero errors; all reports and payloads are identical across modes.

## What this does and does not establish

This is an actual splitting witness for a precisely declared six-arrow multiplicity diagram, not a splitting of an entire supersymmetry representation. Remaining adjacent channels, derivative terms, momentum-dependent source constraints and source/quotient compatibility can obstruct extending it. Neither a full constrained-supermultiplet projector nor irreducibility is proved here.

The next economical extension test is now sharper than another free projector solve. Every candidate source projector is already forced to be P or I-P. For any further adjacent channel with full-coordinate output Y, a nonzero entry in the off-diagonal 2-by-3 block of H=Y^T Y obstructs P commuting with its incoming/outgoing loop. This is a necessary obstruction even without constructing a normalized target basis or proving full row rank for the added channel. Zero cross-Grams alone would not certify a full extension.
