#!/usr/bin/env python3
"""Reproject six previously audited literal h4 rows onto the corrected chain."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
from p06_grade10_full38_post_h4_intersection import nullspace, rank

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_selected8_h4_fulloutput_independent_v1 import (
    factorized_unit_numerator, pbw_reverse, source,
)

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade10-corrected9-h4-six-row-reprojection-preflight-v1.json"
INDEX = list(range(10, 16)) + list(range(26, 30)) + [34]
OUTPUTS = [872, 920, 962, 1976, 2018, 2996]
FILES = {
    "inventory": P06 / "actual-image-curvature-fourform-grade10-h4-eleven-source-inventory.json",
    "source_audit": P06 / "actual-image-curvature-fourform-grade10-selected8-h4-fulloutput-independent-v1.json",
    "ambient_audit": P06 / "actual-image-curvature-fourform-grade10-selected8-h4-six-row-binder-independent-v1.json",
    "corrected16": P06 / "actual-image-curvature-fourform-grade10-h6-h8-corrected-joint-six-row-binder-v1.json",
    "h6_872": P06 / "actual-image-curvature-fourform-grade10-h6-row0-872-corrected16-preflight-v1.json",
    "h10": P06 / "actual-image-curvature-fourform-grade10-h10-corrected-post-h8-two-row-binder-v3.json",
    "later4": P06 / "actual-image-curvature-fourform-grade10-corrected-later-four-row-chain-v1.json",
    "gamma": ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin",
    "pbw": fock.PBW,
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def basis_after_rows(parent, rows):
    pullback = [[sum(Fraction(row[j]) * Fraction(v[j]) for j in range(38))
                 for v in parent] for row in rows]
    null = nullspace(pullback,len(parent))
    child = [[sum(Fraction(v[k]) * Fraction(parent[k][j]) for k in range(len(parent)))
              for j in range(38)] for v in null]
    return child, rank(pullback,len(parent))


def main():
    assert not OUT.exists()
    docs = {k: json.loads(p.read_text()) for k, p in FILES.items() if p.suffix == ".json"}
    assert all(d.get("passed") for d in docs.values())
    assert right_q.right_charge_input(0) == {32768: -1}
    inventory = docs["inventory"]["entries"]
    assert len(inventory) == len(INDEX) == 11
    gamma = np.frombuffer(FILES["gamma"].read_bytes(), dtype="<i2", count=11*32*32,
                          offset=72).astype(np.int64).reshape(11,32,32)
    h = np.eye(32,dtype=np.int64) + gamma[0] @ (gamma[1]+gamma[6])
    local = [(int(h[i,i]),int(h[i,16+i]),int(h[16+i,i]),int(h[16+i,16+i]))
             for i in range(16)]
    assert all(a*d-b*c == 2 for a,b,c,d in local)
    pbw = fock.load_pbw()
    inverse = {state:i for i,state in enumerate(pbw[0])}
    reverse = {o:pbw_reverse(o,pbw,inverse) for o in OUTPUTS}
    raw = [[0]*38 for _ in OUTPUTS]
    for index, entry in zip(INDEX, inventory):
        path = ROOT / entry["split_payload"]
        assert sha(path) == entry["split_payload_sha256"]
        magic = {18:b"P06H10J1",22:b"P06H14J1",26:b"P06H18J1"}[entry["theta_degree"]]
        split = source(path, magic)
        unit, _ = factorized_unit_numerator(split, local)
        after = fock.source_action(32768, fock.terms(unit.items()))
        scale = 1 << (entry["formal_degree"]//2)
        for r, output in enumerate(OUTPUTS):
            numerator = -sum(after.get(state,0)*coef for state,coef in reverse[output].items())
            assert numerator % scale == 0
            raw[r][index] = numerator//scale
        print(index, len(split), len(unit), [raw[r][index] for r in range(6)],flush=True)
    report = {"schema":"p06-grade10-corrected9-h4-six-row-reprojection-preflight-v1",
              "passed":True, "literal_rows":[[0,o] for o in OUTPUTS],
              "source_indices":INDEX,"full38_raw_source_rows":raw,
              "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in FILES.values()},
              "branches":{},
              "scope":"Raw full-output h4 rows and complete same-row h3 ambient zeros are independently historical, but corrected9 source chain is conditional pending h6 row872 and later four-row independent audit. No selector promotion."}
    for sign in ("plus","minus"):
        parent = [[Fraction(x) for x in row] for row in docs["corrected16"]["branches"][sign]["corrected_full38_source_basis"]]
        assert len(parent) == 16
        h6row = [0]*38
        for index,value in zip(docs["h6_872"]["source_indices"],docs["h6_872"]["full_seven_source_row"]):
            h6row[index] = value
        h10rows = docs["h10"]["full38_target_rows"]
        later = [r["full38_raw_source_row"] for r in docs["later4"]["selected_rows"]]
        child, prior_rank = basis_after_rows(parent,[h6row]+h10rows+later)
        assert prior_rank == 7 and len(child)==9
        projected = [[sum(Fraction(x)*v[j] for j,x in enumerate(row)) for v in child] for row in raw]
        h4rank = rank(projected,9)
        report["branches"][sign] = {"prior_seven_row_rank_on_corrected16":prior_rank,
                                    "conditional_source_dimension":9,
                                    "h4_six_row_rank":h4rank,
                                    "conditional_post_h4_dimension":9-h4rank,
                                    "h4_selected9_rows":[[str(x) for x in row] for row in projected],
                                    "conditional_full38_source_basis":[[str(x) for x in row] for row in child]}
        print(sign,"h4 rank",h4rank,"conditional residual",9-h4rank,flush=True)
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(OUT,sha(OUT))


if __name__ == "__main__":
    main()
