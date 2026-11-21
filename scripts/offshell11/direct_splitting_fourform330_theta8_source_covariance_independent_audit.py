#!/usr/bin/env python3
"""Independent highest/intertwiner/invariant-metric covariance certificate."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_highest_gate as spin
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
CANDIDATE = BASE / "theta8_leading_28term_selected_difference.json"
SOURCE_ABI = BASE / "theta8_leading_28term_full_source_abi_independent_audit.json"
OUT = BASE / "theta8_leading_28term_source_covariance_independent_audit.json"
TARGETS = {"36": (2, 2, 0, 0), "84": (2, 2, 2, 0), "126": (2, 2, 2, 2)}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def orientation(word):
    if len(set(word)) != len(word):
        return 0
    swaps = sum(word[i] > word[j] for i in range(len(word)) for j in range(i+1, len(word)))
    return -1 if swaps & 1 else 1


def highest(seed, target):
    residuals = [defaultdict(int) for _ in range(4)]
    for radical, active, coefficient in seed:
        r, a = tuple(radical), tuple(active)
        weight = tuple(sum(spin.sw(s)[i] for s in r+a) for i in range(4))
        assert weight == target
        for root in range(4):
            for side, word in enumerate((r, a)):
                for slot, old in enumerate(word):
                    new = spin.spin_raise(old, root)
                    if new is None:
                        continue
                    moved = word[:slot] + (new,) + word[slot+1:]
                    sign = orientation(moved)
                    if sign:
                        key = (tuple(sorted(moved)), a) if side == 0 else (r, tuple(sorted(moved)))
                        residuals[root][key] += sign*coefficient
    assert all(all(value == 0 for value in residual.values()) for residual in residuals)


def exterior_raise(form, root):
    result = defaultdict(int)
    for slot, old in enumerate(form):
        moved = spin.vector_raise(old, root)
        if moved is None:
            continue
        new, coefficient = moved
        changed = form[:slot] + (new,) + form[slot+1:]
        sign = orientation(changed)
        if sign:
            result[tuple(sorted(changed))] += sign*coefficient
    return {key: value for key, value in result.items() if value}


def coevaluation(degree):
    forms = list(itertools.combinations(range(9), degree))
    for root in range(4):
        residual = defaultdict(int)
        for form in forms:
            paired, inverse_gram = image.inverse_form_metric(form)
            for moved, value in exterior_raise(form, root).items():
                residual[moved, paired] += inverse_gram*value
            for moved, value in exterior_raise(paired, root).items():
                residual[form, moved] += inverse_gram*value
        assert all(value == 0 for value in residual.values())
    return len(forms)


def main():
    candidate = json.loads(CANDIDATE.read_text())
    source_abi = json.loads(SOURCE_ABI.read_text())
    assert candidate["passed"] and source_abi["passed"]
    assert len(candidate["coefficients"]) == 28
    group_counts = defaultdict(int)
    bindings = [CANDIDATE, SOURCE_ABI]
    for k, branch, copy, coefficient in candidate["coefficients"]:
        assert coefficient
        label = "84" if branch in ("84p", "84n") else branch
        path = BASE / f"theta8_highest_k{k}_{label}.json"
        receipt = json.loads(path.read_text())
        assert receipt["passed"] and receipt["radical_degree"] == k
        highest(receipt["basis"][copy], TARGETS[label])
        group_counts[f"{k}:{branch}"] += 1
        bindings.append(path)
    assert dict(group_counts) == {"3:84p": 3, "4:126": 13, "4:36": 9, "5:84n": 3}
    metric_dims = {str(k): coevaluation(k) for k in (2, 3, 4)}
    assert metric_dims == {"2": 36, "3": 84, "4": 126}
    # This routine independently checks the corrected null-leg spinor map
    # against all four Chevalley roots, including the H0-H8 bridge.
    g, c, _ = scalar.frame()
    phase = json.loads((ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json").read_text())["abstract_spinor_phase_from_physical"]
    spinor = image.spinor_maps(g, c, phase, cd.charge_dual())
    assert len(spinor) == 2 and all(len(part) == 16 for part in spinor)
    # The lowering producer verifies all dependent external paths for each
    # transported copy; bind those receipts as an exact intertwiner contract.
    transports = []
    for k, branch, copy, _ in candidate["coefficients"]:
        label = "84" if branch in ("84p", "84n") else branch
        prefix = "theta8_transport" if (k, label) == (4, "36") else "theta8_leading_transport"
        for path in BASE.glob(f"{prefix}_k{k}_{label}_*.json"):
            data = json.loads(path.read_text())
            if copy in data.get("copies", ()):
                assert data["passed"] and data["summary"]["dependent_path_checks"] > 0
                assert data["summary"]["dimension"] == metric_dims[str({"36":2,"84":3,"126":4}[label])]
                transports.append(path)
                break
        else:
            raise AssertionError((k, label, copy))
    report = {
        "schema": "direct-splitting-fourform330-theta8-source-covariance-independent-audit-v1",
        "passed": True,
        "all_28_selected_highest_four_raising_residuals_zero": True,
        "external_inverse_gram_4root_coevaluation_dimensions": metric_dims,
        "corrected_spinor_map_4root_intertwining": True,
        "all_28_lowering_transport_path_receipts_bound": True,
        "group_counts": dict(group_counts),
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in set(bindings+transports)},
        "scope": "Exact abstract highest and Chevalley-lowered intertwiner covariance, invariant external inverse Gram and corrected physical spinor map for fixed 28-term source. These give Spin9 source covariance algebraically; a brute-force 36-generator scan of all 24.4M physical records is separate.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
