#!/usr/bin/env python3
"""Three theta22 20010 D5 longitudinal copies from archived theta18 seeds."""
from __future__ import annotations

import hashlib
import json
import math
import struct
import sys
from collections import defaultdict
from pathlib import Path

from p06_grade16_aux_hook_sources import parse_seed
from p06_grade16_q3_theta22_20100_cyclic import to_cuda
from p06_grade18_hook_highest_seeds import coefficient
from p06_grade20_q3_20100_longitudinal_export import fifth
from p06_psi_gamma_traceless_highest import source_step

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"scripts"))
from generate_level18_direct_kernels import half_groups,highest,weight_basis

BASE=ROOT/"docs/11d-offshell-work/P06"
ARCHIVE=ROOT/"data/eleven_dimensional_spinor_bridge"
PATHS=BASE/"actual-image-curvature-fourform-grade18-q4-theta26-20010-longitudinal.json"
RECEIPT=BASE/"actual-image-curvature-fourform-grade14-q4-theta22-20010-copies.json"


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    label="20010"
    source_basis=weight_basis(18,highest(label),half_groups(0),half_groups(16))
    target_basis=weight_basis(22,highest(label),half_groups(0),half_groups(16))
    old=json.loads(PATHS.read_text());assert old["passed"]
    paths=[tuple(x) for x in old["final_paths"]]
    coeffs=old["integer_path_coefficients"]
    assert len(paths)==len(coeffs)==29
    entries=[];emitted=[]
    for copy in range(1,5):
        seed,archive=parse_seed(label,copy,"i32le",source_basis)
        assert all(not source_step(seed,r,True) for r in range(5))
        highest22={m:v for m in target_basis if (v:=coefficient(m,seed,2))}
        assert all(not source_step(highest22,r,True) for r in range(5))
        if not highest22:
            entries.append({"archive_copy":copy,"emitted":False,"archive_sha256":sha(archive)})
            continue
        state=defaultdict(int)
        for path,c in zip(paths,coeffs):
            if not c:continue
            descendant=highest22
            for root in path:descendant=source_step(descendant,root,False)
            for m,v in descendant.items():state[m]+=c*v
        state={m:v for m,v in state.items() if v}
        assert state and all(not source_step(state,r,True) for r in range(4))
        assert not fifth(state)
        divisor=math.gcd(*state.values())
        state={m:v//divisor for m,v in state.items()}
        positive=BASE/f"actual-image-curvature-fourform-grade14-q4-theta22-20010-copy{copy}-positive-D5.bin"
        positive.write_bytes(b"P06G14L1"+struct.pack("<I",len(state))+
                             b"".join(struct.pack("<Iq",m,v) for m,v in sorted(state.items())))
        payload,phases=to_cuda(state)
        path=BASE/f"actual-image-curvature-fourform-grade14-q4-theta22-20010-copy{copy}-longitudinal.bin"
        path.write_bytes(b"P06PSGH1"+struct.pack("<I",len(payload))+
                         b"".join(struct.pack("<Iq",m,v) for m,v in sorted(payload.items())))
        entries.append({"archive_copy":copy,"archive_sha256":sha(archive),
                        "highest22_support":len(highest22),"D5_support":len(state),
                        "gcd_divisor":divisor,"cyclic_phase":phases,
                        "positive_D5_sha256":sha(positive),
                        "payload":str(path.relative_to(ROOT)),"payload_sha256":sha(path),
                        "emitted":True})
        emitted.append(state)
    assert len(emitted)==4
    assert emitted[3]=={m:-v for m,v in emitted[2].items()}
    # The first three have distinct supports, with the fourth archive seed
    # mapping to minus copy three. Thus the target multiplicity is exactly 3.
    signatures=[frozenset(x) for x in emitted[:3]]
    assert len(set(signatures))==3
    report={"schema":"p06-grade14-q4-theta22-20010-three-copy-v1","passed":True,
            "E3_source":"H3(V) tensor Lambda3(V)",
            "field_projection":"At p=z and A=z wedge B, i_p A=B. The archived H3(V) tensor Lambda3(V) 20010 longitudinal pairing is +21, fixing nonzero projection up to independent Hom scales.",
            "D5_path_count":len(paths),"D5_path_sha256":sha(PATHS),
            "archive_copy4_equals_negative_copy3":True,
            "independent_emitted_copies":[1,2,3],
            "entries":entries,
            "scope":"Three independent theta22 20010 target copies from L² archived seeds, exact D5 lowering and cyclic typing. No C_sigma, Fhat, or null selector claim."}
    RECEIPT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(RECEIPT),[(x["archive_copy"],x.get("D5_support",0)) for x in entries])


if __name__=="__main__":main()
