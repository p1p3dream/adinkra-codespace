#!/usr/bin/env python3
"""Exact H3 times Lambda3 30100 D5 descendant and theta22 cyclic payload."""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import struct
import sys
from collections import defaultdict
from pathlib import Path

from p06_grade16_q3_theta22_20100_cyclic import to_cuda
from p06_grade18_hook_highest_seeds import coefficient
from p06_grade18_q4_20010_longitudinal_export import field_step,field_combine,field_pair,fifth
from p06_grade20_q3_20100_pbw_paths import independent
from p06_grade20_q3_20100_longitudinal_export import rank_kernel
from p06_psi_gamma_traceless_highest import source_step

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"scripts"))
from generate_level18_direct_kernels import half_groups,highest,weight_basis

BASE=ROOT/"docs/11d-offshell-work/P06"
ARCHIVE=ROOT/"data/eleven_dimensional_spinor_bridge/level12_30100_highest_weight_kernel.i16le"
OUT=BASE/"actual-image-curvature-fourform-grade14-q4-theta22-30100-longitudinal.bin"
RECEIPT=BASE/"actual-image-curvature-fourform-grade14-q4-theta22-30100-source.json"


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    # 30100 highest in H3(V) tensor Lambda3(V) is a single highest monomial.
    field_highest={((0,0,0),(0,1,2)):1}
    assert all(not field_step(field_highest,r,True) for r in range(5))
    counts_target=(3,3,3,3,3)
    basis={(0,)*5:[((),field_highest)]}
    profile=[]
    for depth in range(1,sum(counts_target)+1):
        for counts in itertools.product(*(range(x+1) for x in counts_target)):
            if sum(counts)!=depth:continue
            pivots={};accepted=[]
            for root in range(5):
                if not counts[root]:continue
                prior=list(counts);prior[root]-=1
                for path,state in basis.get(tuple(prior),[]):
                    nxt=field_step(state,root,False)
                    if nxt and independent(nxt,pivots):accepted.append((path+(root,),nxt))
            if accepted:basis[counts]=accepted
        profile.append(sum(len(v) for key,v in basis.items() if sum(key)==depth))
    final=basis[counts_target]
    assert len(final)==35
    images=[[field_step(state,r,True) for _,state in final] for r in range(4)]
    images.append([fifth(state,field_step) for _,state in final])
    pivot_rows={};rows=[]
    for block in images:
        for key in sorted(set().union(*(set(v) for v in block))):
            row=[v.get(key,0) for v in block]
            if independent({i:x for i,x in enumerate(row) if x},pivot_rows):rows.append(row)
    rank,kernel=rank_kernel(rows,len(final))
    assert rank==34 and len(kernel)==1
    den=math.lcm(*(x.denominator for x in kernel[0]))
    coeffs=[int(x*den) for x in kernel[0]]
    g=math.gcd(*coeffs);coeffs=[x//g for x in coeffs]
    field=field_combine([x for _,x in final],coeffs)
    assert field and all(not field_step(field,r,True) for r in range(4))
    assert not fifth(field,field_step)
    coordinate=field.get(((5,5,5),(0,1,2)),0)
    pairing,hits=field_pair(field,((5,5,5),(0,1,2)))
    assert coordinate and pairing
    source_basis=weight_basis(12,highest("30100"),half_groups(0),half_groups(16))
    target_basis=weight_basis(22,highest("30100"),half_groups(0),half_groups(16))
    raw=ARCHIVE.read_bytes();assert len(raw)==2*len(source_basis)
    values=struct.unpack("<"+"h"*len(source_basis),raw)
    seed12={m:v for m,v in zip(source_basis,values) if v}
    assert all(not source_step(seed12,r,True) for r in range(5))
    seed22={m:v for m in target_basis if (v:=coefficient(m,seed12,5))}
    assert seed22 and all(not source_step(seed22,r,True) for r in range(5))
    state=defaultdict(int)
    for (path,_),c in zip(final,coeffs):
        if not c:continue
        descendant=seed22
        for root in path:descendant=source_step(descendant,root,False)
        for m,v in descendant.items():state[m]+=c*v
    state={m:v for m,v in state.items() if v}
    assert state and all(not source_step(state,r,True) for r in range(4))
    assert not fifth(state,source_step)
    divisor=math.gcd(*state.values())
    state={m:v//divisor for m,v in state.items()}
    payload,phases=to_cuda(state)
    OUT.write_bytes(b"P06PSGH1"+struct.pack("<I",len(payload))+
                    b"".join(struct.pack("<Iq",m,v) for m,v in sorted(payload.items())))
    report={"schema":"p06-grade14-q4-theta22-30100-v1","passed":True,
            "E3_domain":"H3(V) tensor Lambda3(V)",
            "abstract_highest":"v1 cubed tensor (v1 wedge v2 wedge v3)",
            "path_profile":profile,"D5_path_count":len(final),"D5_raising_rank":rank,
            "D5_paths":[list(p) for p,_ in final],"integer_path_coefficients":coeffs,
            "physical_coordinate":coordinate,"opposite_invariant_pairing":str(pairing),
            "pairing_hits":hits,
            "archived_seed_sha256":sha(ARCHIVE),"theta22_highest_support":len(seed22),
            "D5_support":len(state),"source_divisor":divisor,
            "cyclic_phase":phases,"payload":str(OUT.relative_to(ROOT)),
            "payload_sha256":sha(OUT),
            "scope":"Unique regular H3⊗Lambda3 30100 line, nonzero longitudinal physical projection, theta22 D5 source and exact cyclic GPU payload. C_sigma, Fhat, selector untested."}
    RECEIPT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(RECEIPT),len(state),pairing)


if __name__=="__main__":main()
