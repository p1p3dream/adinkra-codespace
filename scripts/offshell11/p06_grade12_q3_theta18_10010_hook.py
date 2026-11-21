#!/usr/bin/env python3
"""Exact E3 10010 Clebsch, D5 descendant and cyclic grade12 source."""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import struct
import sys
from collections import defaultdict
from pathlib import Path

from p06_grade14_q2_theta18_00010_copies import cyclic
from p06_grade18_q4_20010_longitudinal_export import field_step, field_combine, field_pair, fifth
from p06_grade20_q3_20100_pbw_paths import independent
from p06_grade20_q3_20100_longitudinal_export import rank_kernel
from p06_grade20_q3_20100_cyclic_payload import weight
from p06_psi_gamma_traceless_highest import source_step

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"scripts"))
from generate_level18_direct_kernels import half_groups, highest, weight_basis

BASE = ROOT/"docs/11d-offshell-work/P06"
ARCHIVE = ROOT/"data/eleven_dimensional_spinor_bridge/level18_10010_highest_weight_kernel.i16le"
PAYLOAD = BASE/"actual-image-curvature-fourform-grade12-q3-theta18-10010-longitudinal.bin"
OUT = BASE/"actual-image-curvature-fourform-grade12-q3-theta18-10010-hook.json"


def sha(path:Path)->str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main()->None:
    # The correct regular domain is H²(V)⊗Λ³(V), not Sym²(V)⊗Λ⁴(V).
    field_seed={((0,0),(1,2,3)):-1,((0,1),(0,2,3)):1,
                ((0,2),(0,1,3)):-1,((0,3),(0,1,2)):1}
    assert all(not field_step(field_seed,r,True) for r in range(5))
    target=(1,1,1,2,2)
    basis={(0,)*5:[((),field_seed)]}
    profile=[]
    for depth in range(1,sum(target)+1):
        for counts in itertools.product(*(range(n+1) for n in target)):
            if sum(counts)!=depth:continue
            pivots={};accepted=[]
            for root in range(5):
                if not counts[root]:continue
                prior=list(counts);prior[root]-=1
                for path,state in basis.get(tuple(prior),[]):
                    nxt=field_step(state,root,False)
                    if nxt and independent(nxt,pivots):accepted.append((path+(root,),nxt))
            if accepted:basis[counts]=accepted
        profile.append(sum(len(v) for k,v in basis.items() if sum(k)==depth))
    final=basis[target]
    assert len(final)==11
    images=[[field_step(state,r,True) for _,state in final] for r in range(4)]
    images.append([fifth(state,field_step) for _,state in final])
    rows=[]
    for block in images:
        for key in sorted(set().union(*(set(v) for v in block))):
            rows.append([v.get(key,0) for v in block])
    rank,kernel=rank_kernel(rows,len(final))
    assert rank==10 and len(kernel)==1
    den=math.lcm(*(x.denominator for x in kernel[0]))
    coefficients=[int(x*den) for x in kernel[0]]
    divisor=math.gcd(*coefficients)
    coefficients=[x//divisor for x in coefficients]
    field=field_combine([state for _,state in final],coefficients)
    assert field and all(not field_step(field,r,True) for r in range(4))
    assert not fifth(field,field_step)
    coordinate=field.get(((5,5),(0,1,2)),0)
    pairing,hits=field_pair(field,((5,5),(0,1,2)))
    assert coordinate and pairing
    source_basis=weight_basis(18,highest("10010"),half_groups(0),half_groups(16))
    blob=ARCHIVE.read_bytes();assert len(blob)==2*len(source_basis)
    values=struct.unpack("<"+"h"*len(source_basis),blob)
    seed={m:v for m,v in zip(source_basis,values) if v}
    assert seed and all(not source_step(seed,r,True) for r in range(5))
    state=defaultdict(int)
    for (path,_),c in zip(final,coefficients):
        if not c:continue
        descendant=seed
        for root in path:descendant=source_step(descendant,root,False)
        for mask,value in descendant.items():state[mask]+=c*value
    state={m:v for m,v in state.items() if v}
    assert state and all(not source_step(state,r,True) for r in range(4))
    assert not fifth(state,source_step)
    assert all(weight(m)==(2,2,2,0,0) for m in state)
    gcd=math.gcd(*state.values())
    state={m:v//gcd for m,v in state.items()}
    payload,phases=cyclic(state)
    PAYLOAD.write_bytes(b"P06PSGH1"+struct.pack("<I",len(payload))+
                        b"".join(struct.pack("<Iq",m,v) for m,v in sorted(payload.items())))
    report={"schema":"p06-grade12-q3-theta18-10010-hook-v1","passed":True,
            "regular_source_domain":"H²(V) tensor Lambda³(V)",
            "field_highest_support":len(field_seed),"D5_path_profile":profile,
            "D5_path_count":len(final),"D5_raising_rank":rank,
            "D5_paths":[list(path) for path,_ in final],
            "integer_path_coefficients":coefficients,
            "physical_coordinate":coordinate,"physical_opposite_pairing":str(pairing),
            "pairing_hits":hits,"archive_sha256":sha(ARCHIVE),
            "archive_highest_support":len(seed),"D5_support":len(state),
            "D5_integer_divisor":gcd,"five_D5_raising_checks":True,
            "cyclic_phase":phases,"formal_degree":14,
            "payload":str(PAYLOAD.relative_to(ROOT)),"payload_sha256":sha(PAYLOAD),
            "scope":"Unique regular E3 10010 longitudinal map with nonzero invariant field pairing and exact theta18 cyclic source. Free Hom scale. No C_sigma, Fhat or selector."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),len(state),coordinate,pairing)


if __name__=='__main__':main()
