#!/usr/bin/env python3
"""Independent block-rotor replay of all grade16 q4/q5 common-input jets."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

from p06_grade18_hook_common_parameter_jets import read, formal_from_theta, GAMMA
from p06_psi_gamma_traceless_highest import source_step
from p06_selector_exterior_block_rotor import transform

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = BASE / "actual-image-curvature-fourform-grade16-aux-hook-common-jets.json"
OUT = BASE / "actual-image-curvature-fourform-grade16-aux-hook-common-jets-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    producer = json.loads(PRODUCER.read_text())
    assert producer["passed"] and len(producer["entries"]) == 3
    gamma = np.frombuffer(GAMMA.read_bytes(), dtype="<i2", count=11*32*32,
                          offset=72).astype(np.int64).reshape(11,32,32)
    inverse = np.eye(32,dtype=np.int64)-gamma[0]@(gamma[1]+gamma[6])
    entries=[]
    bindings={str(PRODUCER.relative_to(ROOT)):sha(PRODUCER)}
    for entry in producer["entries"]:
        label,copy,theta=entry["label"],entry["copy"],entry["theta_degree"]
        source=BASE/f"actual-image-curvature-fourform-grade16-aux-{label}-theta{theta}-longitudinal-copy{copy}.bin"
        state=read(source,b"P06G16L1")
        for root in (2,1,0):state=source_step(state,root,False)
        formal=formal_from_theta(state,theta)
        split=transform(formal,inverse)
        assert len(split)==entry["split_terms"]
        bindings[str(source.relative_to(ROOT))]=sha(source)
        blocks=[]
        for block in entry["blocks"]:
            path=ROOT/block["split_payload"]
            saved=read(path,b"P06H16J1")
            direct={m:v//2 for m,v in split.items() if (m&65535).bit_count()==block["N"]}
            assert len(direct)==block["source_terms"]
            assert all(v%2==0 for m,v in split.items() if (m&65535).bit_count()==block["N"])
            assert saved==direct and sha(path)==block["split_payload_sha256"]
            bindings[str(path.relative_to(ROOT))]=sha(path)
            blocks.append([block["N"],block["height"],len(saved)])
        entries.append({"label":label,"copy":copy,"split_terms":len(split),"blocks":blocks})
    report={"schema":"p06-grade16-aux-hook-common-jets-independent-audit-v1","passed":True,
            "entries":entries,"input_sha256":bindings,
            "scope":"Independent all-mask positive-D5 lowering, C/top, disjoint block Spin-rotor and physical one-half replay of q4/q5 split jets. No Fhat selector inference."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":main()
