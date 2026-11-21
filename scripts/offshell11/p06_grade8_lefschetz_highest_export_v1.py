#!/usr/bin/env python3
"""Materialize seven small, exact wedge-raised grade-eight highest seeds."""

import hashlib
import json
import math
import struct
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from generate_level18_direct_kernels import half_groups, highest, weight_basis
from p06_grade18_hook_highest_seeds import coefficient
from p06_psi_gamma_traceless_highest import source_step

P06 = ROOT / "docs/11d-offshell-work/P06"
PRE = P06 / "actual-image-curvature-fourform-grade8-primitive-lefschetz-preflight-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade8-lefschetz-highest-export-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    pre = json.loads(PRE.read_text())
    assert pre["passed"] and len(pre["groups"]) == 3
    records = []
    bindings = {str(PRE.relative_to(ROOT)): sha(PRE)}
    for group in pre["groups"]:
        label, source_level, target_level = (group[k] for k in
                                             ("label", "source_level", "target_level"))
        source_basis = weight_basis(source_level, highest(label), half_groups(0), half_groups(16))
        target_basis = weight_basis(target_level, highest(label), half_groups(0), half_groups(16))
        assert len(target_basis) == group["target_weight_basis_size"]
        for entry in group["entries"]:
            path = ROOT / entry["archive"]
            blob = path.read_bytes()
            assert hashlib.sha256(blob).hexdigest() == entry["archive_sha256"]
            fmt = "i" if path.suffix == ".i32le" else "h"
            assert len(blob) == struct.calcsize("<"+fmt)*len(source_basis)
            seed = {mask: value for mask, value in
                    zip(source_basis, struct.unpack("<"+fmt*len(source_basis), blob)) if value}
            state = {mask: value for mask in target_basis
                     if (value := coefficient(mask, seed, group["wedge_power"]))}
            assert len(state) == entry["target_highest_support"]
            assert all(not source_step(state, root, True) for root in range(5))
            digest = hashlib.sha256()
            for mask, value in sorted(state.items()):
                digest.update(struct.pack("<Iq", mask, value))
            assert digest.hexdigest() == entry["target_highest_record_sha256"]
            gcd = math.gcd(*state.values())
            assert gcd > 0
            primitive = {mask: value//gcd for mask, value in state.items()}
            output = P06 / (f"actual-image-curvature-fourform-grade8-theta{target_level}-"
                            f"{label}-copy{entry['copy']}-highest-v1.bin")
            assert not output.exists()
            output.write_bytes(b"P06G08H1"+struct.pack("<I", len(primitive))+
                               b"".join(struct.pack("<Iq", mask, value)
                                        for mask, value in sorted(primitive.items())))
            bindings[str(path.relative_to(ROOT))] = sha(path)
            records.append({"theta": target_level, "irrep": label, "copy": entry["copy"],
                            "seed_support": len(primitive), "gcd_divisor": gcd,
                            "payload": str(output.relative_to(ROOT)),
                            "payload_sha256": sha(output), "payload_bytes": output.stat().st_size,
                            "first_cell": list(min(primitive.items()))})
    assert len(records) == 7
    report = {"schema": "p06-grade8-lefschetz-highest-export-v1", "passed": True,
              "records": records, "total_payload_bytes": sum(r["payload_bytes"] for r in records),
              "input_sha256": bindings,
              "scope": "Seven exact primitive highest vectors obtained by Lefschetz wedge from archived lower-level seeds, primitive gcd normalization and all-five raising checks. D5 longitudinal routes, field Clebsch, cyclic payload and C/Fhat selector remain open."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT), report["total_payload_bytes"])


if __name__ == "__main__":
    main()
