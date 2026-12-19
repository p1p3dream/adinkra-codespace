# The 2+3 projector fails its next concrete extension

## Accepted result

Seal: `064c1e65eb0bf6c933ca6af8dcb6f2e13bf2b2eb302ed36315a49366bff56fd6`.
Result family: `results/constrained_construction_20010_shared_centralizer_v1`.
All 31 direct artifact/input bindings agree locally and remotely.

The expanded TEN-arrow exterior multiplicity diagram has scalar commutant. Its only idempotents are zero and the identity. Consequently the previously certified nontrivial 2+3 projector on the five degree14 `01002` copies does not extend through the shared `11001`, four-copy `20010`, and `30001` channels.

This is an exact extension obstruction, not a count of failed trial basis vectors.

## How the obstruction was established

1. The original six arrows left exactly `X_old = a P + b (I-P)`, with `P=diag(1,1,0,0,0)`.
2. The Lefschetz certificate identified P with primitive degrees {4,6}, explaining why another complete one-step loop at the same vertex could not remove it.
3. Two actual new wedge maps from `20010`, each with rank 3, supplied the longer shared-target path. Both targets are complete three-copy multiplicity spaces.
4. The new source Gram, two output Grams, and old/new shared-target cross-Gram define a complete 88-equation system on 34 variables: a,b and unrestricted 4x4 X,Z.
5. GPU modular elimination gives rank 33. The exact nonzero identity vector satisfies all 88 equations, proving the matching characteristic-zero rank upper bound. Thus the rational kernel is exactly the common scalar identity.

In particular a=b is forced. Neither P nor I-P survives, even allowing every new 4x4 endomorphism rather than a guessed diagonal ansatz.

Checks: 104,875 shared ambient masks agree, Gram ranks are 4,3,3,3, all 88 exact identity equations vanish, and a literal change of a produces four nonzero residuals. Raw signed128 Gram data, positive contents, the complete integer system and modular elimination output are exported.

Normal/memcheck/synccheck/replay took 0.221/0.469/0.353/0.199 seconds. Both sanitizers reported zero errors and all four payloads agree. All coefficient arithmetic ran on the GPU.

## Boundary for the constrained construction

This is the connected finite exterior diagram, with its specified complete target channels and invariant adjoints. It is NOT the full momentum-dependent supercharge module. It does not settle derivative-mixing projectors, the actual constrained-source restriction, gauge equivalences, or off-shell closure. A source restriction or quotient can change the available copy spaces and arrows; this raw-diagram obstruction must not be silently transferred to that altered category.

The immediate useful next step is therefore a category join: identify the image of these exact copy spaces and arrows in the intended constrained source/gauge quotient, or identify the next physically retained connected block. Another free projector solve on the same complete diagram would be redundant: its commutant is already proved scalar. Enlarging unrelated raw component diagrams is not a substitute for that constrained-source join.

## Recovery pointers

- Six-arrow commutant: `7b6ac6d0337e5d2caf6e3da3d5695e29f1f0292c85b0e95fe8840aa765dfbadc`.
- Primitive-degree gap: `8350f3dca772463860f65551c16e963095a7ebc70d7f0bebf5adc00dbca73314`.
- Two actual new maps: `89e45508fe12101fd6155c72f7b690ea06942cf33048b71079dbf46a92f74cbd`.
- Decisive shared-target obstruction: `064c1e65eb0bf6c933ca6af8dcb6f2e13bf2b2eb302ed36315a49366bff56fd6`.
