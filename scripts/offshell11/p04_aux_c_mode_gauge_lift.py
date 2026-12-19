#!/usr/bin/env python3
"""Exact C-mode gauge preimage for pure longitudinal form11-X0 auxiliary."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

from certify_charge_channel_basis import product
from p04_aux330_composition_screen import ETA, gamma_data, word
from p04_aux65_composition_screen import source_coefficients as hook65_source
from p04_aux_hook_projector import hook

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "aux_c_mode_gauge_lift.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    G, C = gamma_data()
    mode = defaultdict(int)
    evaluations = 0
    for epsilon in range(32):
        selected_beta, weight = C[epsilon]

        def add(key, beta, value):
            nonlocal evaluations
            evaluations += 1
            if beta == selected_beta:
                mode[key] += weight * value

        for rank in range(4):
            for axes in itertools.combinations(range(11), rank):
                if rank and 0 in axes:
                    position = axes.index(0)
                    other = tuple(a for a in axes if a != 0)
                    beta, sign = product(C, word(G, other))[epsilon]
                    add((f"form{rank}_X0", axes), beta,
                        ETA[0] * (-1 if position % 2 else 1) * sign)
                if 0 not in axes:
                    beta, sign = product(C, word(G, (0,) + axes))[epsilon]
                    add((f"form{rank}_X1", axes), beta, sign)
        for index, beta, value in hook65_source(C, G, 0, epsilon):
            add(("hook1", index), beta, value)
        for rank in (2, 3):
            for i in range(11):
                for axes in itertools.combinations(range(11), rank):
                    for beta, value in hook(rank, i, axes, 0, epsilon).items():
                        add((f"hook{rank}", i, axes), beta, value)
    mode = {str(key): value for key, value in mode.items() if value}
    assert mode == {str(("form1_X0", (0,))): -32}
    result = {
        "passed": True,
        "momentum": "e0",
        "gauge_preimage": "(1/32) sum_epsilon C_{beta,epsilon} X_beta Kpsi(e0)epsilon",
        "exact_result": "-e0 in form11-X0 copy, zero in every other displayed auxiliary copy",
        "raw_nonzero_coordinates": mode,
        "candidate_source_coordinate_evaluations": evaluations,
        "basis_counts": {"scalar_copy": 1, "form11_copies": 2,
                         "form55_copies": 2, "form165_copies": 2,
                         "hook65_copies": 1, "hook429_copies": 1,
                         "hook1430_copies": 1},
        "scope": "Exact full ten-copy A gauge-image membership of the pure longitudinal form11-X0 vector at p=e0. It does not by itself prove any new fermion cross block or other auxiliary gauge maps.",
        "source_sha256": {str(path.relative_to(ROOT)): sha(path)
                          for path in (ROOT / "scripts/offshell11/p04_aux65_composition_screen.py",
                                       ROOT / "scripts/offshell11/p04_aux_hook_projector.py",
                                       ROOT / "scripts/offshell11/p04_aux_form_degree01_screen.py")},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(mode, evaluations)


if __name__ == "__main__":
    main()
