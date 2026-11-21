# P00 premise ledger

Date: 2026-10-27. Scope: local read-only baseline audit. No research producer or GPU job was executed.

## Verified at the file and header level

- The six legacy payloads have the source-declared eight-byte magic values and exact expected lengths. The five component payloads have C++ statistics layouts whose field offsets and values agree with their JSON reports. The basis payload has no statistics header.
- Full SHA-256 hashes of all six payloads match the earlier P00 baseline. The checked payloads total approximately 359 MB. Array offsets, element types, counts, and flattening orders are recorded in `legacy-layouts.json`.
- The 231 physical bosons, 352 fermions, and 98 gauge parameters are distinct from the 232-entry padded boson stride. `QGAUGEP1` stores `six_FB`, not unscaled `FB`.
- The existing component reports label their results as prototypes. A passed report or a matching payload hash does not independently establish a global closure certificate.
- The five runner receipts have now been rechecked against 47 local source/binary hashes and 60 stage files in `runner-bindings-v2.json`. Four modes per family retain expected coverage and clean sanitizer markers. This establishes local continuity of the reported prototype histories only.
- `producer-elf-abi-v1.json` independently reads the five runner-bound producer probe binaries. All five hashes match their runner bindings, and their ELF headers explicitly identify 64-bit little-endian x86-64 Linux binaries. This corroborates the architecture portion of the array-layout assumption without proving historical execution provenance or the compiler's struct offsets.
- `producer-stats-layout-v1.json` extracts the final producer `Stats` declaration from each of the five runner-bound source files and cross-compiles it for x86-64 Linux with 31 static field-offset assertions and five structure-size assertions. All pass. This corroborates the recorded header layout with an independent compiler target, not the historical compiler or a portable coefficient export.

## Conditional or unresolved

- A separate read-only Python verifier now reconstructs deterministic samples of BF, six_FB, KB, and KF from the pinned Majorana payload and the declared component formulas. It also checks 2,000 random/structured bosonic gauge-closure entries, 100 forced nonzero bosonic witnesses, 1,100 fermionic gauge/Euler-closure entries including 100 forced gauge entries, 500 two-sided Euler inverse entries, and full 5,808-entry translation and reducibility-H3 joins. These checks are not a full coefficient replay of the historical identities.
- The layout interpretation assumes the producer's x86-64 C++ ABI with four-byte `unsigned`/`int` and eight-byte aligned `unsigned long long`. The pinned ELF headers independently confirm x86-64 and little-endian; a separate x86-64 cross-compile of the source `Stats` declarations confirms all 31 recorded field offsets and five sizes. This is stronger ABI corroboration but still not a portable coefficient export, the original compiler's layout dump, or proof of which exact binary produced each historical payload.
- The primary short source is pinned to arXiv:0903.0259v1. The longer primary Parts I, II and IV explicitly fix unweighted brackets, source signature `(+,-,...,-)`, purely imaginary gamma and Dirac-bar/charge-conjugation rules, direct component transformations, and the boson-only linearized hatted field strength; see `source-equations.md`. All 31,223,808 frozen BF/six_FB coefficients match those tensor patterns under a formal same-gamma-word comparison. The chosen `Gamma_P=i Gamma_I` realization passes every printed Part II matrix property, and the `chi=-i` Dirac-bar scalar adapter passes both interaction branches. The Fourier phase, full Majorana/Grassmann real structure, translation/gauge algebra and Euler/action joins are still not one accepted physical dictionary.
- A separate published-source typed gamma dictionary concerns arXiv:2305.19898 and explicitly leaves its full source-field phase join open. The historical free Euler reference join is a prototype and does not replay its source binary. Neither can be substituted for the missing arXiv:0903.0259 supersymmetry normalization bridge.
- The five component runner path dependencies are bound at the local receipt level. Historical dirty-source state at the original execution time and a complete transitive build/toolchain graph remain unverified.
- `PACKETS.json` continues to say `P00: not_started`, while `P00/STATUS.md` records a started but incomplete baseline. The packet plan was not altered during this audit.

## Next P00 checks

1. Extend the sampled coefficient controls to a portable full replay with a separately budgeted, exact GPU verifier; first bound the operation count, memory, inputs, and queue-lock protocol.
2. Export the producer ABI constants or a portable coefficient export and compare against the six legacy arrays.
3. Pin the source version, equation/page, and exact conversion for each component transformation law.
4. Extend the dependency inventory through runner inputs and review P00 acceptance only after the convention dictionary has no ambiguous phase or dimension in the import path.

P02 import and production arithmetic remain gated by P00 acceptance. No off-shell construction or new closure result follows from the present file-level audit.
