#!/usr/bin/env python3
"""Certify the complete eight-column higher-band vector gauge kernel."""
import contextlib
import hashlib
import io
import json
import struct
import tempfile
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, lcm
from pathlib import Path

from seal_vector_hook_fourform_gate import (
    ROOT, inventory, multiplicity, packed_gamma, wedge_weights, weight_product,
)
from weight5_fourform_templates import generate

BASE = ROOT / "results/fk_eq40_20261031"
GPU = BASE / "weight5-fourform-gpu"
PRIOR = BASE / "vector-hook-fourform-gate.json"
OUT = BASE / "weight5-fourform-vector-gauge-kernel.json"
CU = ROOT / "cuda/fk_weight5_fourform_v1.cu"
TEMPLATE = Path(__file__).with_name("weight5_fourform_templates.py")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def choose_columns(records, p):
    basis, chosen = {}, []
    for j, *values in records:
        row = [z % p for z in values]
        for k, b in sorted(basis.items()):
            if row[k]:
                row = [(v - row[k] * w) % p for v, w in zip(row, b)]
        if any(row):
            k = next(i for i, z in enumerate(row) if z)
            basis[k] = [(z * pow(row[k], -1, p)) % p for z in row]
            chosen.append(j)
    return chosen


def exact_kernel(m):
    n = len(m)
    a = [list(map(Fraction, row)) for row in m]
    pivots = []
    for j in range(n):
        r = len(pivots)
        k = next((i for i in range(r, n) if a[i][j]), None)
        if k is None:
            continue
        a[r], a[k] = a[k], a[r]
        a[r] = [z / a[r][j] for z in a[r]]
        for i in range(n):
            if i != r:
                a[i] = [v - a[i][j] * w for v, w in zip(a[i], a[r])]
        pivots.append(j)
    basis = []
    for j in range(n):
        if j in pivots:
            continue
        x = [Fraction(0)] * n
        x[j] = Fraction(1)
        for i, k in enumerate(pivots):
            x[k] = -a[i][j]
        denom = lcm(*(v.denominator for v in x))
        y = [int(v * denom) for v in x]
        assert gcd(*y) == 1
        assert all(sum(u * v for u, v in zip(row, y)) == 0 for row in m)
        basis.append(y)
    return len(pivots), basis


def hook_descendant_inventory():
    v = [(0,) * 5] + [tuple(2 * sign * (i == j) for i in range(5))
                       for j in range(5) for sign in (-1, 1)]
    s = list(product((-1, 1), repeat=5))
    lam2s = wedge_weights(s, 2)
    target = (2, 2, 2, 0, 0)
    rows = {}
    for k, d in ((2, 429), (5, 4290)):
        x = (weight_product(Counter(v), wedge_weights(v, k))
             - wedge_weights(v, k - 1) - wedge_weights(v, k + 1))
        assert sum(x.values()) == d
        rows[str(k)] = [multiplicity(weight_product(x, Counter(v)), target),
                        multiplicity(weight_product(x, lam2s), target)]
    assert rows == {"2": [0, 1], "5": [0, 2]}
    return rows


def main():
    prior = json.loads(PRIOR.read_text())
    assert prior["matched_relative_variance_vector_trial_annihilated_by_X2_X5"]
    counts, _ = inventory()
    assert counts == prior["next_hom_inventory_weight3_potential_weight5_curvature"]["counts"]
    index = GPU / "template-index.json"
    with tempfile.TemporaryDirectory() as tmp:
        packed = Path(tmp) / "case.bin"
        log = io.StringIO()
        with contextlib.redirect_stdout(log):
            generate(packed)
        assert log.getvalue() == index.read_text()
        blob = packed.read_bytes()
    assert hashlib.sha256(blob).hexdigest() == "4cc19b6b19d82987e5115c700bd55151be01de02a5e3fe9d245f193c0547ee54"
    assert digest(CU) == "ebae3d75efe4a7d0636b203453c23929b48d540d419a3d9ba68e448c9d69768d"
    templates = json.loads(index.read_text())
    # Conservative signed atomic sum bound for every exact preselection
    # bucket, including repeated same-sign updates by all orbit terms.
    records = list(struct.iter_unpack("<5i", blob[8+384+57*24:]))
    max_bucket_bound = max(
        sum(abs(t[-1]) for t in records[c["offsets"][0]:c["offsets"][1]])
        * (1024 if c["kind"] == 0 else 32) * 22
        for c in templates["cases"][:-1]
    )
    assert max_bucket_bound < 2**31
    sketch = (GPU / "sketch.txt").read_bytes()
    sk_modes = ("sketch", "sketch-replay", "sketch-memcheck")
    ga_modes = ("gauge", "gauge-replay", "gauge-memcheck", "gauge-racecheck", "gauge-synccheck")
    gauge = (GPU / "gauge.txt").read_bytes()
    assert all((GPU / f"{mode}.txt").read_bytes() == sketch for mode in sk_modes)
    assert all((GPU / f"{mode}.txt").read_bytes() == gauge for mode in ga_modes)
    for mode in ("sketch-memcheck", "gauge-memcheck", "gauge-synccheck"):
        assert "ERROR SUMMARY: 0 errors" in (GPU / f"{mode}.log").read_text()
    assert "0 hazards displayed (0 errors, 0 warnings)" in (GPU / "gauge-racecheck.log").read_text()
    mutant = (GPU / "gauge-pbw-mutant.txt").read_bytes()
    assert mutant != gauge
    s = [list(map(int, line.split())) for line in sketch.decode().splitlines()]
    assert [r[0] for r in s] == list(range(56)) and all(len(r) == 65 for r in s)
    chosen = [0, 3, 4, 6, 51, 53, 54, 56]
    for p in (65521, 65537):
        assert choose_columns(s[:51], p) == chosen[:4]
        assert choose_columns(s[51:], p) == chosen[4:7]
    packed_lit = struct.unpack("384b", packed_gamma())
    def act(a, u):
        return (1 if u > 0 else -1) * packed_lit[a * 32 + abs(u) - 1]
    for omit in range(4):
        word = []
        for spinor in range(1, 33):
            v = act(11, spinor)
            for a in reversed([a for a in range(4) if a != omit]):
                v = (-1 if a == 0 else 1) * act(a, v)
            word.append(v)
        assert all(word[abs(v) - 1] == -(1 if v > 0 else -1) * (s + 1)
                   for s, v in enumerate(word))
    header, *lines = gauge.decode().splitlines()
    _, count, _, *peaks = header.split()
    assert int(count) == 11 * (4 * 35960 + 66 * 496 + 286)
    peaks = list(map(int, peaks))
    assert len(peaks) == 8 and max(peaks)**2 * int(count) < 2**63
    g = [list(map(int, row.split())) for row in lines]
    assert len(g) == 8 and all(len(row) == 8 for row in g)
    assert g == list(map(list, zip(*g)))
    # For the scalar column each of the 44 vector/omission choices gives
    # 16 descending D pairs with unit bilinear times 22. No row collides
    # at fixed vector parameter because the four q_o q_b are distinct.
    assert g[7][7] == 11 * 4 * 16 * 22**2 == 340736
    rank, kernel = exact_kernel(g)
    assert rank == 3 and len(kernel) == 5
    exact_potential = [0, 0, 0, 0, 1, 0, 0, 0]
    assert exact_potential in kernel
    assert templates["cases"][51]["edges"] == [0, 0, 1, 0, 1, 1]
    survivors = [v for v in kernel if v != exact_potential]
    assert all(any(v[:4] + v[7:]) for v in survivors)
    mutant_gram = [list(map(int, row.split())) for row in mutant.decode().splitlines()[1:]]
    assert any(sum(v * w for v, w in zip(row, x)) != 0
               for row in mutant_gram for x in kernel)

    # Distinct Weyl symbols give 4+3, and the scalar input is disjoint.
    # Every tensor contraction is Lorentz equivariant in the relative dual
    # trial. F0123 is a single component but all source and PBW coordinates
    # are included, so its vanishing implies that of the irreducible target.
    # Koszul potential-only kernel: exact p wedge B2, with B2 from the unique
    # H first-D map to Lambda2. The scalar and D^3 momentum-zero blocks
    # cannot contribute to that kernel.
    report = {
        "schema": "fk-weight5-fourform-vector-gauge-kernel-v1",
        "passed": True,
        "source_sha256": digest(CU),
        "input_sha256": templates["sha256"],
        "cuda_sm": "89",
        "cuda_binary_sha256": "f51ac7ba914f9d44091a2f869363b094c3aa0dae27dd977d6ef730940fad020d",
        "pattern_count": len(templates["cases"]),
        "literal_template_records": templates["records"],
        "column_ids": chosen,
        "column_order": "4 H_D3, 3 H_qD, 1 (i/2) Psi_D2",
        "potential_rank": 8,
        "sketch_bucket_atomic_sum_bound": max_bucket_bound,
        "gauge_trial": "relative dual projector and delta Psi=p(Xi)/11; use q=i*p/2 and an overall gauge multiply 11; use q wedge A for curvature",
        "tested_curvature_component": [0, 1, 2, 3],
        "complete_formal_rows_in_this_component": int(count),
        "gauge_entry_peaks": peaks,
        "gauge_exact_gram": g,
        "exact_gauge_rank": rank,
        "potential_kernel_dimension": 5,
        "primitive_potential_kernel_basis": kernel,
        "identically_zero_curvature_potential_line": exact_potential,
        "closed_curvature_kernel_dimension_in_trial": 4,
        "primitive_independent_curvature_representatives": survivors,
        "bare_curvature_rank": 7,
        "hook_potential_descendant_dimensions_p_then_D2": hook_descendant_inventory(),
        "remaining_outside_hook_potential_descendants": {
            "dimension_lower_bound": 1,
            "witness": "The fourth curvature representative has coefficient 1440 of the scalar candidate. With H=0 and an independent Psi jet its curvature is nonzero. X2 and X5 are both zero on H=0, so this curvature is not d of a weight-3 potential that factors through just the two hooks."
        },
        "curvature_quotient_proof": "At potential weight 3 the Koszul kernel is q wedge B2 with B2 in the unique constant-in-q first-D H to Lambda2 Hom. Candidate 51 is a nonzero element of this line (it contains the explicit q wedge factor). The four other kernel vectors are independent modulo that line.",
        "coverage": "All PBW orders and formal momenta at the selected four-form component are streamed on all eleven relative-variance vector parameter columns. Irreducibility of Lambda4 over the complexified Lorentz group and equivariance of tensor contractions lift that component identity to all components. The rephasing leaves the kernel dimension invariant.",
        "physical_FK_completed": False,
        "boundary": "These four independent regular higher-band closed operators pass only this vector gauge trial. They have weight 5, not the missing weight-3 physical curvature. No gravitino descendant, full target K, physical normalization, or decisive physical 77-column solve follows.",
        "checked_file_sha256": {str(path.relative_to(ROOT)): digest(path) for path in (
            PRIOR, CU, TEMPLATE, Path(__file__), index, *(p for p in sorted(GPU.iterdir()) if p != index)
        )},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(digest(OUT))


if __name__ == "__main__":
    main()
