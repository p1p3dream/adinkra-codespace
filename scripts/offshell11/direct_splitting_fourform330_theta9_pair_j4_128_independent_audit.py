#!/usr/bin/env python3
"""Independent exact 72-coordinate theta-nine j4/type128 target pairing."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import direct_splitting_fourform330_d1_320_theta4_image as bridge
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
from direct_splitting_fourform330_theta9_one_coordinate_independent_audit import source_records

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = BASE / "theta9_pair_j4_128_sector_v2.json"
HIGHEST = BASE / "theta9_target_highest_j4_128.json"
W320 = BASE / "theta9_w320_physical_highest.json"
PREFLIGHT = BASE / "theta10_lift_preflight.json"
PHASE = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = BASE / "theta9_pair_j4_128_independent_audit.json"
SOURCES = [BASE / f"theta8_leading_28term_physical_k{tag}.bin"
           for tag in ("3_84p", "4_126", "4_36", "5_84n")]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def orientation(labels):
    assert len(set(labels)) == len(labels)
    return -1 if sum(labels[i] > labels[j] for i in range(len(labels))
                     for j in range(i+1, len(labels))) & 1 else 1


def gaussian(value):
    a, b = int(round(value.real)), int(round(value.imag))
    assert value == complex(a, b)
    return a, b


def main():
    primary = json.loads(PRIMARY.read_text())
    highest = json.loads(HIGHEST.read_text())
    w320 = json.loads(W320.read_text())
    preflight = json.loads(PREFLIGHT.read_text())
    assert all(x["passed"] for x in (primary, highest, w320, preflight))
    phase = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    g, c, h = scalar.frame()
    maps = bridge.spinor_maps(g, c, phase, cd.charge_dual())
    owner = defaultdict(list)
    for copy, seed in enumerate(highest["basis"]):
        for radical, active, coefficient in seed:
            owner[tuple(radical), tuple(active)].append((copy, coefficient))
    pivots = []
    diagonal = 1
    for copy in range(36):
        candidates = [(abs(entries[0][1]), key, entries[0][1])
                      for key, entries in owner.items()
                      if len(entries) == 1 and entries[0][0] == copy]
        assert candidates
        _, (radical, active), coefficient = min(candidates)
        mapped = [maps[0][i] for i in radical]+[maps[1][i] for i in active]
        labels = [label for label, _ in mapped]
        factor = orientation(labels)
        for _, z in mapped:
            factor *= complex(*z)
        mask = sum(1 << label for label in labels)
        assert mask.bit_count() == 9 and (mask & 65535).bit_count() == 4
        pivots.append((radical, active, coefficient, mask, gaussian(factor)))
        diagonal *= coefficient
    assert len({item[3] for item in pivots}) == 36
    assert diagonal == primary["exterior_pivot_minor_diagonal_product"]
    for copy, item in enumerate(pivots):
        expected = primary["exterior_pivot_rows"][copy]
        assert item == (tuple(expected["radical"]), tuple(expected["active"]),
                        expected["abstract_coefficient"], expected["physical_mask"],
                        tuple(expected["physical_phase"]))
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual = [c@matrix@(-c) for matrix in gamma]
    projected = sextic.projected_actions(gamma, c, metric, dual)
    forms = list(itertools.combinations(range(11), 4))
    inverse = defaultdict(list)
    for formid, form in enumerate(forms):
        for beta, action in enumerate(projected[form]):
            for a, alpha, value in action:
                inverse[a, alpha, beta].append((formid, gaussian(value)))
    B = np.kron(np.diag(metric), -c)
    covectors = []
    for index in w320["blocks"]["128"]["selected_independent_seed_indices"]:
        vector = np.zeros(352, dtype=complex)
        for a, alpha, re, im in w320["blocks"]["128"]["projected_basis_sparse"][index]:
            vector[a*32+alpha] = complex(re, im)
        covectors.append([(i, gaussian(value)) for i, value in enumerate(vector@B) if value])
    assert len(covectors) == 2
    momentum = c@g[1]
    paction = [(beta, rho, int(momentum[beta, rho]))
               for beta in range(32) for rho in range(32) if momentum[beta, rho]]
    assert [list(entry) for entry in paction] == preflight["momentum_term_active_spinor_entries"]
    query = defaultdict(list)
    for spin_copy, covector in enumerate(covectors):
        for exterior_copy, (_, _, _, target, _) in enumerate(pivots):
            rowid = 36*spin_copy+exterior_copy
            for flat, (wr, wi) in covector:
                a, alpha = divmod(flat, 32)
                for beta, rho, psign in paction:
                    if not(target >> rho & 1):
                        continue
                    source = target ^ (1 << rho)
                    sign = -1 if (source & ((1 << rho)-1)).bit_count() & 1 else 1
                    for formid, (ar, ai) in inverse[a, alpha, beta]:
                        real = sign*psign*(wr*ar-wi*ai)
                        imag = sign*psign*(wr*ai+wi*ar)
                        if real or imag:
                            query[formid, source].append((rowid, real, imag))
    values = [[0, 0] for _ in range(72)]
    records = hits = 0
    for path in SOURCES:
        for formid, mask, re, im in source_records(path):
            for rowid, ar, ai in query.get((formid, mask), ()):
                values[rowid][0] += re*ar-im*ai
                values[rowid][1] += re*ai+im*ar
                hits += 1
            records += 1
    assert records == 24411536
    assert values == primary["projected_momentum_values"]
    assert hits == primary["relevant_action_hits"]
    assert sum(any(value) for value in values) == 35
    assert values[0] == [15611904, 0]
    report = {
        "schema": "direct-splitting-fourform330-theta9-pair-j4-128-independent-audit-v1",
        "passed": True,
        "exterior_highest_copies": 36,
        "W320_highest_copies": 2,
        "singleton_pivot_product": str(diagonal),
        "all_72_exact_target_coordinates_match": True,
        "nonzero_target_coordinates": 35,
        "first_nonzero": [0, 0, 15611904, 0],
        "physical_records_replayed": records,
        "relevant_action_hits": hits,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PRIMARY, HIGHEST, W320, PREFLIGHT, PHASE, *SOURCES)},
        "scope": "Complete invariant target coordinate detection for theta-nine j4/type128 and fixed theta-eight momentum residual, with gamma-generated action and all source records. Theta-ten correction image and other target blocks remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
