# Torus window: independent hand-audit queue, 14 December 2026

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

Path prefix: `docs/11d-offshell-work/P05/p05_scalar_U_level_six_20261213/comparison_tower/`

| File | SHA-256 |
|---|---|
| [STRICT-VISIBLE.md](STRICT-VISIBLE.md) | `1473deaafdd8db7a8a306a382fa963d890a0a3e564ba23533570bdd23e334c05` |
| [BOUNDARY117.md](BOUNDARY117.md) | `b9ba02a8f66c69391d80813e5c12382dec6dda5731f01c511115694618f1e2f2` |
| [JACOBI32.md](JACOBI32.md) | `47ff810c9e684ca4b1f90e8e8e8151384d29b5afbcea02c2c659d0198b51fea1` |
| [DIRAC-WALL.md](DIRAC-WALL.md) | `32b85be4ac710ec63dbab9e3a5710ddd82818db14001dd8fe050d35d474dbc4e` |
| [PAIR-TOWER.md](PAIR-TOWER.md) | `dd06f93a5188aad3409539073d98b8058a36b5e40181d570fc9baf41e2a29d8c` |
| [CENTRAL-PHASE.md](CENTRAL-PHASE.md) | `c9d6ce56254059c33552c53ba8d1529c53ad20d436677da8dbca7c23ba12ebc1` |
| [TRANSVERSE-TOWER.md](TRANSVERSE-TOWER.md) | `d1c25cbc91a80f8520dd740f402e2050b7b6bbf0adfe5f7ed969e5e2b45ddcf4` |
| [M2-SPECTRUM.md](M2-SPECTRUM.md) | `7e3c16eb4009904628ea43d8990d7d84aaae3db528078ff8f46829b9dec4ed36` |
| [PAIRED-ORBIT.md](PAIRED-ORBIT.md) | `4bef5d8c943d9a754aac0e700003754605e9a955e519ddc049672a534dec87df` |
| [TWIST117.md](TWIST117.md) | `13b9f78476289766ee583837a40564e7fdcd6a5fac391aa6bff48a98f3ee47a9` |

The first five are the requested prior inputs. The next five are new.
A hash identifies bytes, not approval.

| A. Contract | B. Upstream trace | C. Run or proof control |
|---|---|---|
| CENTRAL-PHASE: strong test, g in H | DIRAC-WALL induction and interlacing; leading local heat coefficient | Sol heat and descent review; ten_toruswall |
| TWIST117: full bracket, H a maximal torus, direct or ordinary error | CENTRAL-PHASE, DIRAC-WALL endpoints | ten_twistwall, ten_twisterror.verified, ten_torusrows |
| TRANSVERSE-TOWER: visibility costs and weaker model | DIRAC-WALL first jets, PAIR-TOWER normal modification | ten_toruswall contractions; exact commutator |
| PAIRED-ORBIT: strong test only, algebraic | generic homogeneous bundle, conjugate orientations | Sol orbit review; ten_pairphase |
| M2-SPECTRUM: periods versus off-shell operators | membrane charge integrals and commuting involutions | ten_toruswall signs, no dynamics simulated |

**Do not combine the two examples.** One has a visible vertex and wave
but a proper same-rank generic kernel. The other has rational generic
simplicity but no regular row and no punctured null field fibre.
Neither is the requested strong model. For the latter's spectrum a
replacement must abandon stability under the normalized projector
entry and finite generation over the scaled spectral coordinates at
the vertex. For the minimal twist the residual tasks include the
all-label unmultiplied restriction problem and a simultaneous regular
lattice and null specialization. Degenerate brackets and stabilizers
with transverse five-forms need not obey the unique-twist result.

Reproduce the small integer controls from this directory:

    set -e
    set -o pipefail
    out=$(mktemp -d)
    for n in ten_toruswall ten_pairphase ten_twistwall ten_twisterror ten_torusrows; do
        rustc --edition 2021 -O -C overflow-checks=on "$n.rs" -o "$out/$n"
        log="$n.log"
        if [ "$n" = ten_twisterror ]; then log="$n.verified"; fi
        "$out/$n" | cmp - "$log"
    done
    shasum -a 256 -c torus117.sha256

The partial initial ten_twisterror.log is not used. The five controls
do not launch physical calculations or rerun archived searches.

Sol hand review 01a275bb-a0bf-79c1-a0d3-021b51717e68 checked TWIST117
including the 54 error bound, signed-permutation transport, leading
coefficient and completed transcript, and TRANSVERSE-TOWER B3
including commutator recovery. It was not an independent execution.
