# Audit inputs: completions and changed symmetry, 14 December 2026

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

Directory: `docs/11d-offshell-work/P05/p05_scalar_U_level_six_20261213/comparison_tower/`

| Prior input | SHA-256 |
|---|---|
| [STRICT-VISIBLE.md](STRICT-VISIBLE.md) | 1473deaafdd8db7a8a306a382fa963d890a0a3e564ba23533570bdd23e334c05 |
| [BOUNDARY117.md](BOUNDARY117.md) | b9ba02a8f66c69391d80813e5c12382dec6dda5731f01c511115694618f1e2f2 |
| [JACOBI32.md](JACOBI32.md) | 47ff810c9e684ca4b1f90e8e8e8151384d29b5afbcea02c2c659d0198b51fea1 |
| [EQUATION495.md](EQUATION495.md) | 807052a62d25b45f04ac8752be33c9461d2740142edb6a8d5242d87419583bcb |

| A. Contract | B. Upstream and new step | C. Checks |
|---|---|---|
| [COMPLETION117](COMPLETION117.md): ordinary bracket, algebraic versus closed submodules | TWO-KERNELS and BOUNDARY117; compact projection and total differential injection | Sol hand check; separate one-sign product control, no analytic BV simulation |
| [EXTRA-ODD](EXTRA-ODD.md): larger invariance test | OPPOSITE and ACTUAL117; independent equation-trivial generators | Sol hand check and matrix units in ten_extras |
| [PAIR-TOWER](PAIR-TOWER.md): central tensors and countably infinite auxiliaries | EXACT120 and WAVE120; incidence bundle and strict normal modification | Sol parity correction and interlacing check; ten_pairtower and ten_extras |

In the incidence proof the finite stabilizer fibre has doubled first
coordinate at most 4+4+4=12. The common D5 type in B4 was checked
for all 336 possible tails through this bound; the same interlacing
inequalities are independent of the unbounded first coordinate.
Replacing the last slot by zero fails on 126 half-integral tails.
The character check does not certify existence of an ordinary
vertex. The two infinite examples do not supply one.

Reproduction from this directory (no archived search jobs):

    out=$(mktemp -d)
    for n in ten_pairtower ten_extras; do
        rustc --edition 2021 -O -C overflow-checks=on "$n.rs" -o "$out/$n" || exit 1
        "$out/$n" | cmp - "$n.log" || exit 1
    done
    shasum -a 256 -c tower-boundary.sha256

The peer scope is described in each note. None of the hand checks
is a second execution of the physical calculations.
