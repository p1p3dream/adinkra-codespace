#!/usr/bin/env python3
"""All-mask GPU-to-Lefschetz normalization of grade12 h7 geometric jets."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import numpy as np

from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step
from p06_selector_exterior_block_rotor import transform
from p06_curvature_fourform_grade24_selector_weight_preflight import form_source, sign, wedge_l
from p06_grade24_h3_f1_probe import GAMMA

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = P06 / "actual-image-curvature-fourform-grade12-h7-geometric-first-jets.json"
OUT = P06 / "actual-image-curvature-fourform-grade12-h7-geometric-scale-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    blob = path.read_bytes()
    assert blob[:8] == b"P06PSGH1"
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12*n
    return dict(struct.unpack_from("<Iq", blob, 12+12*i) for i in range(n))


def main():
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"]
    blob = GAMMA.read_bytes()
    gamma = np.frombuffer(blob, dtype="<i2", count=11*32*32,
                          offset=72).astype(np.int64).reshape(11,32,32)
    inverse = np.eye(32,dtype=np.int64)-gamma[0]@(gamma[1]+gamma[6])
    charge = np.zeros((32,32),dtype=np.int64)
    for i in range(32):
        charge[i,31-i] = sign(i)
    v4 = form_source(gamma,charge,(6,7,8,9),16)
    assert v4 == {(1<<30)|(1<<31):-16}
    entries = []
    for q,power,N in ((2,7,7),(4,5,5),(6,3,3),(8,1,1)):
        theta = 12 + 2*q
        path = P06/f"actual-image-curvature-fourform-grade12-q{q}-theta{theta}-00010-longitudinal.bin"
        positive = reconstruct(read(path),theta,-1)
        for root in (2,1,0):
            positive = source_step(positive,root,False)
        formal = formal_from_theta(positive,theta)
        gpu = {mask:value//2 for mask,value in transform(formal,inverse).items()
               if (mask&65535).bit_count()==N}
        direct = v4
        for divisor in range(1,power+1):
            direct = wedge_l(direct,divisor)
        direct = {mask:value//2 for mask,value in direct.items()}
        factor = -(1<<power)
        assert gpu == {mask:factor*value for mask,value in direct.items()}
        item = next(e for e in primary["entries"] if e["q"]==q)
        assert len(direct)==item["split_support"]
        entries.append({"q":q,"L_power":power,"radical_degree":N,
                        "support":len(direct),"physical_to_GPU_scale":factor,
                        "first_GPU_cell":list(min(gpu.items())),
                        "source_sha256":sha(path)})
        print(q,len(direct),factor,flush=True)
    report = {"schema":"p06-grade12-h7-geometric-scale-independent-audit-v1",
              "passed":True,"entries":entries,
              "input_sha256":{str(PRIMARY.relative_to(ROOT)):sha(PRIMARY),
                              str(GAMMA.relative_to(ROOT)):sha(GAMMA)},
              "scope":"All-mask q2/q4/q6/q8 GPU cyclic-to-split geometric normalization. The direct divided Lefschetz v4 seed must be scaled by -2^L_power to match the complete grade12 source-column coordinate. No h7 target or correction inference."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":
    main()
