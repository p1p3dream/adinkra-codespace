#!/usr/bin/env python3
"""Independent all-mask relation for the two theta-18 00100 target copies."""

from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path


ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"


def sha(p:Path)->str:return hashlib.sha256(p.read_bytes()).hexdigest()
def parse(p:Path)->dict[int,int]:
    b=p.read_bytes();assert b[:8]==b"P06PSGH1"
    n=struct.unpack_from("<I",b,8)[0];assert len(b)==12+12*n
    d=dict(struct.unpack_from("<Iq",b,12+12*i) for i in range(n))
    assert len(d)==n and all(m.bit_count()==14 for m in d)
    return d


def main()->None:
    path=P06/"actual-image-curvature-fourform-grade16-q1-theta18-00100-copies.json"
    receipt=json.loads(path.read_text());assert receipt["passed"]
    copies=[]
    for item in receipt["entries"]:
        p=ROOT/item["payload"]
        assert sha(p)==item["payload_sha256"]
        d=parse(p);assert len(d)==item["payload_support"]
        assert max(map(abs,d.values()))==item["max_abs"]
        copies.append(d)
    geometric_path=P06/"actual-image-curvature-fourform-grade16-q1-theta18-00100-longitudinal.bin"
    assert sha(geometric_path)==receipt["geometric_payload_sha256"]
    geometric=parse(geometric_path)
    assert geometric=={m:8*v for m,v in copies[1].items()}
    outside=len(set(copies[0])-set(geometric))
    assert outside==270474 and len(copies[0])==275808 and len(copies[1])==6006
    out=P06/"actual-image-curvature-fourform-grade16-q1-two-copy-independent-audit.json"
    result={"schema":"p06-grade16-q1-two-copy-independent-audit-v1","passed":True,
            "input_sha256":{str(path.relative_to(ROOT)):sha(path)},
            "copy_supports":[len(x) for x in copies],
            "copy1_masks_outside_geometric":outside,
            "geometric_equals_eight_times_copy2_all_masks":True,
            "scope":"Target-side two-copy independence and all-mask geometric relation only. Physical Hom scales free; no C_sigma/Fhat/selector inference."}
    out.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(out,sha(out))


if __name__=="__main__":main()
