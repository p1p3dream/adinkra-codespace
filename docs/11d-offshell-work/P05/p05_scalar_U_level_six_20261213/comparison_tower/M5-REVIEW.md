# Five-form window: hand-audit packet, 14 December 2026

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## Prior inputs

Directory: `docs/11d-offshell-work/P05/p05_scalar_U_level_six_20261213/comparison_tower/`

| File | SHA-256 |
|---|---|
| [STRICT-VISIBLE.md](STRICT-VISIBLE.md) | `1473deaafdd8db7a8a306a382fa963d890a0a3e564ba23533570bdd23e334c05` |
| [BOUNDARY117.md](BOUNDARY117.md) | `b9ba02a8f66c69391d80813e5c12382dec6dda5731f01c511115694618f1e2f2` |
| [JACOBI32.md](JACOBI32.md) | `47ff810c9e684ca4b1f90e8e8e8151384d29b5afbcea02c2c659d0198b51fea1` |
| [DIRAC-WALL.md](DIRAC-WALL.md) | `32b85be4ac710ec63dbab9e3a5710ddd82818db14001dd8fe050d35d474dbc4e` |
| [PAIR-TOWER.md](PAIR-TOWER.md) | `dd06f93a5188aad3409539073d98b8058a36b5e40181d570fc9baf41e2a29d8c` |
| [CENTRAL-PHASE.md](CENTRAL-PHASE.md) | `c9d6ce56254059c33552c53ba8d1529c53ad20d436677da8dbca7c23ba12ebc1` |

**Scope correction.** CENTRAL-PHASE excludes a single geometric
simple when its central-lift hypothesis holds. It does not exclude
all two-form spectra over rational T. PAIRED-ORBIT realizes rational
cancellation but has no punctured null field fibre or nonzero regular
row. This packet considers the additional transverse five-form case
without assuming the two-form problem solved.

## Use on each orbit

1. [M5-FLATS](M5-FLATS.md): choose one of the listed embedded
   stabilizer tori and the continuous minimum-norm coordinates,
   check maximality and quotient by its compact normalizer. The
   168 rows are not 168 discrete spectra. For B only there are
   40 rows, for B plus Z 42.
2. [M5-POLES](M5-POLES.md), [M5-CIRCLE](M5-CIRCLE.md),
   [M5-UNIFORM](M5-UNIFORM.md): discard every rank-one row.
   Discard rank-four toral preimages, and the SU(5) case. At most
   50+11+2=63 embedded types remain for general tuples, and at
   most 14+5+1=20 for B only. With regular Z, rank four is out,
   leaving at most 61 general or 20 without A. These are upper
   counts, not certified realizations of a field module. Apply
   polynomiality for all fixed tensor tests and whole-box support
   on all remaining H and fibres.
3. [M5-VERTEX](M5-VERTEX.md): impose the common directional limits
   and covariant line identities. No presentation finite over the
   central coordinates at the vertex works with absent or simple
   longitudinal A. Adding a commuting five-form on the old polynomial
   tower does not remove its proper same-cardinal invariant kernel.
4. [M5-PERIOD](M5-PERIOD.md): require zero central coordinates
   in the closure at every nonzero null point, not a finite menu
   of nonzero fixed periods. This is necessary, not sufficient for
   the actual wave and first normal.

No model meeting all the strengthened conditions is produced.
For the remaining ranks the tests are necessary conditions, not a
claim that every parameter choice has already failed one of them.

## A/B/C ledger

| A. Contract | B. Trace | C. Check |
|---|---|---|
| Closed geometric classification | DIRAC-WALL compact reduction, signed weights, Lie centralizers | ten_m5flat + ten_m5lie; Sol 01a275ce-3465-76e3-95b1-957087f6b3e0 |
| Spectral harmonic test and SU(5) exclusion | DIRAC-WALL endpoint pairs; CENTRAL-PHASE descent | ten_m5pole; Sol 01a275cc-35a0-7211-ae0b-a87795f46f8c and 01a275d1-0434-7973-ae84-be27c0a1dec9 |
| Rank one with components | Pole localization; full tuple weight lattice | ten_m5circle + ten_m5index + ten_m5uniform; Sol 01a275d4-08e8-73e1-95b3-fd8b19fa5144 identified the uniformity issue |
| Regular rows, spectral finite generation and old tower | TRANSVERSE-TOWER first jet and central multiplication | ten_m5period + ten_toruswall; Sol 01a275d1-0434-7973-ae84-be27c0a1dec9 for common limit and 28 bound |
| M5 interpretation | Townsend (41)-(42), Hackett-Jones, Page and Smith (47)-(54) | ten_m5period integer tensors and direct wave restriction, no supergravity background calculation |

Reproduce in this directory, with no archived search or physical probe:

    set -e
    set -o pipefail
    shasum -a 256 -c m5-window.sha256
    out=$(mktemp -d)
    for n in flat lie pole period circle index uniform; do
        rustc --edition 2021 -O -Awarnings -C overflow-checks=on "ten_m5$n.rs" -o "$out/$n"
        "$out/$n" | cmp - "ten_m5$n.log"
    done

The lie and circle readers consume the flat log. The uniform
reader consumes the entire circle log, not only the flagged rows.
The first compile attempt on the Lie reader had a stray closing
brace; it produced no witness. Only the corrected source and its
successful output are inputs to the review.

Final Sol hand check 01a275d6-e958-7ea0-aeb4-f819bd1d9662 confirmed
the order of quantifiers for the 102 rows, the three mod-three exceptions
and cancellation of common multiplicity before reduction. It did not
independently execute the readers. The compact stabilizer upper bound
in M5-VERTEX B4 is an additional argument after the reviewed 28 bound.
