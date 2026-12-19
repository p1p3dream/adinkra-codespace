#!/usr/bin/env python3
"""Direct original-action check of the guided j5 k6 pre-adjoint zero."""

import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch

BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
OUT = BASE / "theta12_j5_preadjoint_independent_audit_v1.json"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def mul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def add(d, key, x):
    a = d[key]
    d[key] = (a[0] + x[0], a[1] + x[1])


def main():
    _, action = batch.probe.actions()
    w = json.loads(batch.W.read_text())
    cov = w["highest_covectors"]["16"]["covector_rows"]
    assert len(cov) == 4
    report = json.loads((BASE / "theta12_j5_guided_p3_v1.json").read_text())
    assert report["passed"] and len(report["target_masks"]) == 17
    result = {}
    for typ, branch, length in (("36", "36", 2), ("84", "84p", 3),
                                ("84", "84n", 3), ("126", "126", 4)):
        formmap = defaultdict(list)
        for ext_index, ext in enumerate(itertools.combinations(range(9), length)):
            paired, metric = batch.image.inverse_form_metric(ext)
            paired_index = list(itertools.combinations(range(9), length)).index(paired)
            for form, coefficient in batch.image.vector_transport(ext, branch).items():
                z = batch.image.gaussian(metric * coefficient)
                formmap[batch.FORMS[form]].append((paired_index, z))
        output = defaultdict(lambda: (0, 0))
        for sign, covector in ((1, cov[0]), (-1, cov[2])):
            for flat, wr, wi in covector:
                a, alpha = divmod(flat, 32)
                for beta in range(32):
                    for form, ar, ai in action[a, alpha, beta]:
                        x = mul((wr * sign, wi * sign), (ar, ai))
                        for ext, z in formmap.get(form, ()):
                            add(output, (beta, ext), mul(x, z))
        radical = {k: v for k, v in output.items() if k[0] < 16 and v != (0, 0)}
        active = {k: v for k, v in output.items() if k[0] >= 16 and v != (0, 0)}
        assert not radical
        assert len(active) == report["structural_projected_action"][branch]["k5_active_action_nonzero"]
        result[branch] = {"k6_radical_nonzero": 0, "k5_active_nonzero": len(active)}
    assert [result[b]["k5_active_nonzero"] for b in ("36", "84p", "84n", "126")] == [0, 0, 26, 0]
    audit = {"schema": "theta12-j5-preadjoint-independent-audit-v1", "passed": True,
             "branches": result, "all_k6_weight_columns_annihilated_before_highest_projection": True,
             "bindings": {str(p.relative_to(ROOT)): sha(p) for p in
                          (batch.W, BASE / "theta12_j5_guided_p3_v1.json")},
             "scope": "Independent original projected-action/Covector/form-transport accumulation on all radial and active spinor slots. The covector difference copy0 minus copy2 annihilates every k6 radical slot before any highest-source projection in all four external branches; k5 active support survives only 84n. This is a 17-mask necessary-row ABI check, not complete j5 target coverage or first-lift theorem."}
    assert not OUT.exists()
    OUT.write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
