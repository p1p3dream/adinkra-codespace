# An irreducible 117 carrier for the 256-state wave on the punctured null cone

**Release candidate for review, 8 December 2026.** The explicit 117 carrier is simple over the pinned generic field for the joint action of all generic supercharges and the connected generic little group. Its matched field and equation lattices descend on an algebraic neighborhood of the punctured null cone. At each nonzero null momentum the equation kernel, modulo genuine gauge, is the ordinary 256-state wave, using the archived ordinary polynomial-resolution comparison. The carrier is not absolutely simple after quadratic splitting. The result does not cover zero momentum, supply a kinetic action, or assert simplicity at every momentum.

1. [Pinned construction and eigenvector](proof/pinned.md): what the 117 witness generates and why its own lattice carries the wave.
2. [Generic transport](proof/transport.md) and [punctured-null proof](proof/punctured-null.md): why this is the same physical wave on intersecting charts, not merely a dimension match.
3. [Correction](proof/correction.md): the earlier cubic exclusions on an incorrectly ordered operator are withdrawn. This proof does not use them.

## Reproduce the checks

Run from this directory. The Python replay uses Python 3.11 or later and the standard library; no project dependencies or original scratch paths are needed.

```sh
python3 -I checks/replay.py
cd lean
lean --version    # Lean 4.19.0; lean-toolchain pins this for elan
lean Certificate.lean
lean NullFibre.lean
```

**What Lean checks.** The 140 exact eigenvector equations for the same nonzero 117 witness used in the proof, the single pole-cancellation equation, and all 15 wave-matching equations. The generator reads the hash-pinned rational inputs, clears positive denominators and emits explicit integer identities. The replay rejects a checked-in Lean file that differs from regeneration. The certificate uses kernel reduction, not an external solver or a placeholder. A second Lean file identifies the kernel of the reduced diagonal map with the 256 wave coordinates **given** the asserted Smith form.

**What Lean does not check.** Derivation of the matrix from the field complex, the Smith form itself, the representation-theoretic simplicity argument, the ordinary polynomial comparison and the chart descent are not Lean theorems here. See the mathematical proofs and exact computational evidence for those steps. In particular, this is not a full formalization of punctured-cone irreducibility.

## Evidence

The replay authenticates all evidence bundles and runs three independent checks: the 124-minor lower bound, the literal gauge-corrected wave and first divided normal, and the standalone 117 eigenvector/lattice equations. The complete literal 140-column field/equation data are included for inspection; the quick replay does not reconstruct the entire field frame. Archived construction scripts in the bundles retain their original paths and are not portable build commands. Use the commands above for the portable checks.

The three ambient proof inputs are [the finite atlas](proof/p05_full32_cartan_finite_atlas-20261203.md), [the saturated equation target](proof/p05_full32_cartan_saturated_equation_target-20261203.md), and [first-normal naturality](proof/p05_full32_cartan_first_normal_naturality-20261203.md). Original sealed artifacts are unmodified. Links in the accompanying proof notes are adapted to this release layout; citations marked “upstream archive” identify earlier project inputs not bundled here.
