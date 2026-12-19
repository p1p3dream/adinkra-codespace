#!/usr/bin/env python3
"""Bind the two-copy rank-120 three-form gauge and transverse GPU receipts."""

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06/rank120-a3-ward-v2"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


inputs = [
    ROOT / "cuda/p06_a3_rank120_gauge_highest_v1.cu",
    ROOT / "cuda/primitive_scalar_pbw_rectangular_v1.cuh",
    ROOT / "cuda/primitive_degree16_scalar.cu",
    ROOT / "cuda/scalar_constraint_weight_basis.cuh",
    ROOT / "results/primitive_scalar_pbw_v2/device.json.bin",
    ROOT / "docs/11d-offshell-work/P06/actual-image-a3-gauge-highest-two-copy.bin",
    ROOT / "docs/11d-offshell-work/P06/actual-image-a3-transverse-highest-two-copy.bin",
    ROOT / "docs/11d-offshell-work/P06/actual-image-a3-saved-seed-join.json",
    ROOT / "docs/11d-offshell-work/P06/actual-image-a3-two-copy-lazy-pbw.json",
]
bindings = {str(path.relative_to(ROOT)): sha(path) for path in inputs}
stages = {}
for mode in ("gauge", "transverse"):
    files = [BASE / f"{mode}_{stage}.json" for stage in ("normal", "memcheck", "synccheck", "replay")]
    values = [json.loads(path.read_text()) for path in files]
    assert all(value == values[0] for value in values)
    assert len({sha(path) for path in files}) == 1
    assert values[0]["passed"] and values[0]["mode"] == mode
    for sanitizer in ("memcheck", "synccheck"):
        assert "ERROR SUMMARY: 0 errors" in (BASE / f"{mode}_{sanitizer}.log").read_text()
    stages[mode] = {
        "result": values[0],
        "report_sha256": sha(files[0]),
        "sanitizer_log_sha256": {tool: sha(BASE / f"{mode}_{tool}.log") for tool in ("memcheck", "synccheck")},
    }
gauge, transverse = stages["gauge"]["result"], stages["transverse"]["result"]
assert gauge["image_rank"] == 0 and gauge["image_nonzero"] == [0, 0]
assert all(value > 0 for value in gauge["raw_nonzero"])
assert transverse["image_rank"] == 2 and all(value > 0 for value in transverse["image_nonzero"])
assert int(transverse["exact_minor"]) != 0
mutation_path = BASE / "gauge_mutation.json"
mutation = json.loads(mutation_path.read_text())
assert mutation["image_rank"] == 1 and mutation["image_nonzero"][1] > 0
assert mutation["image_nonzero"][0] == 0
seal = {
    "schema": "p06-a3-rank120-gauge-transverse-seal-v2",
    "passed": True,
    "host": "stonkbot",
    "gpu": "RTX 4090",
    "gpu_lock": "results/scalar_source_certificate_queue/queue.lock",
    "binary_sha256": "8eac7e278903a93e7121efef306de12494c5514f28919db21c69683a2ccdc107",
    "input_bindings": bindings,
    "stages": stages,
    "mutation_report_sha256": sha(mutation_path),
    "scope": "Exact unit nonnull p=z source-image test. Full 45 gauge orbit follows by Spin10 equivariance; transverse 120 retention follows by irreducibility. M_sigma/N_old source membership and null physical retention are untested.",
}
path = BASE / "seal.json"
path.write_text(json.dumps(seal, indent=2, sort_keys=True) + "\n")
print(sha(path))
