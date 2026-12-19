#!/usr/bin/env python3
"""Bind field Clebsch lineage and common-parameter s normalization for g8."""

import hashlib
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
INVENTORY = P06 / "actual-image-curvature-fourform-grade8-regular-hom-inventory-v1.json"
Q1 = P06 / "actual-image-curvature-fourform-grade8-q1-theta10-cyclic-canary-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade8-field-s-normalization-v1.json"

REFERENCES = {
    (1, "00100"): "actual-image-curvature-fourform-grade10-q1-theta12-00100-source-independent-audit-v1.json",
    (2, "00010"): "actual-image-curvature-fourform-grade10-q2-theta14-source-independent-audit-v1.json",
    (2, "10100"): "actual-image-curvature-fourform-grade10-q2-theta14-source-independent-audit-v1.json",
    (3, "10010"): "actual-image-curvature-fourform-grade10-q3-theta16-source-independent-audit-v1.json",
    (3, "20100"): "actual-image-curvature-fourform-grade10-q3-theta16-source-independent-audit-v1.json",
    (4, "20010"): "actual-image-curvature-fourform-grade10-q4-theta18-20010-source-independent-audit.json",
    (4, "30100"): "actual-image-curvature-fourform-grade10-q4-theta18-30100-source-independent-audit.json",
    (5, "30010"): "actual-image-curvature-fourform-grade10-q5-theta20-30010-source-independent-audit.json",
    (5, "40100"): "actual-image-curvature-fourform-grade10-q5-theta20-40100-source-independent-audit.json",
    (6, "40010"): "actual-image-curvature-fourform-grade10-q6-theta22-40010-h0-independent-audit.json",
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    inv = json.loads(INVENTORY.read_text())
    q1 = json.loads(Q1.read_text())
    assert inv["passed"] and q1["passed"]
    rows = []
    bindings = {str(p.relative_to(ROOT)): sha(p) for p in (INVENTORY, Q1)}
    used = Counter()
    for item in inv["complete_irrep_rows"]:
        primitive_q = item["primitive_momentum_degree"]
        q, power, label = item["momentum_degree"], item["s_power"], item["irrep"]
        assert q == primitive_q+2*power
        assert item["theta"]-2*q == 8
        ref = P06 / REFERENCES[(primitive_q, label)]
        audit = json.loads(ref.read_text())
        assert audit["passed"]
        bindings[str(ref.relative_to(ROOT))] = sha(ref)
        count = item["hom_multiplicity"]
        rows.append({"theta": item["theta"], "irrep": label,
                     "q": q, "primitive_q": primitive_q, "s_power": power,
                     "source_field_space": f"H^{primitive_q-1}(V) tensor Lambda3(V)",
                     "physical_common_parameter_factor": "1/2",
                     "normalized_nonnul_s1_scalar": 1,
                     "free_hom_scales": count,
                     "reference": str(ref.relative_to(ROOT)),
                     "reference_sha256": sha(ref)})
        used[(primitive_q, label)] += count
    assert sum(used.values()) == 47 and len(rows) == len(inv["complete_irrep_rows"])
    report = {"schema": "p06-grade8-field-s-normalization-v1", "passed": True,
              "abstract_channels": 47, "irrep_rows": rows,
              "algebraic_identity": "At p(s)=v1+s*w1 and A'=w1 wedge B, with <v1,w1>=1/2, w1²=0 and B transverse, i_p(s) A'=B/2. A dressed channel is s^r times its primitive field map, so at normalized nonnull s=1 every dressed field Clebsch is the same primitive transverse Clebsch with common factor 1/2.",
              "input_sha256": bindings,
              "scope": "Exact field-space and scalar-dressing lineage at the common physical parameter, binding previous nonzero primitive field Clebsch audits. Free Hom source scaling is retained. This does not independently regenerate every field Clebsch, certify new g8 D5 payloads, null jets, full47 i64/VRAM or C/Fhat selector."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
