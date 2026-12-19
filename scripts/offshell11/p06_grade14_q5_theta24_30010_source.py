#!/usr/bin/env python3
"""Exact H4-Lambda3 30010 D5 source and typed theta24 cyclic payload."""
from __future__ import annotations
import hashlib,itertools,json,math,struct,sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
from p06_grade16_q5_field_pairing import harmonic_trace,monomial_weight,primitive
from p06_grade18_hook_highest_seeds import coefficient
from p06_grade18_q4_20010_longitudinal_export import field_step,field_combine,field_pair,fifth
from p06_grade20_q3_20100_pbw_paths import independent
from p06_grade20_q3_20100_longitudinal_export import rank_kernel
from p06_grade18_q3_20100_cyclic_payload import sign,metric,reverse32,weight
from p06_psi_gamma_traceless_highest import source_step
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT/'scripts'))
from generate_level18_direct_kernels import half_groups,highest,weight_basis
BASE=ROOT/'docs/11d-offshell-work/P06';ARCH=ROOT/'data/eleven_dimensional_spinor_bridge'
OUT=BASE/'actual-image-curvature-fourform-grade14-q5-theta24-30010-longitudinal.bin'
REPORT=BASE/'actual-image-curvature-fourform-grade14-q5-theta24-30010-source.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def cuda(state):
    opp={}
    for m,v in state.items():
        fac=1
        for i in range(32):
            if m>>i&1:fac*=sign(i)
        opp[reverse32(m)]=fac*v
    assert all(weight(m)==(-2,-2,-2,0,0) for m in opp)
    assert all(not source_step(opp,r,False) for r in range(4))
    ans={};phases=set()
    for m,v in opp.items():
        inp=m^0xffffffff;formal=reverse32(inp);d=formal.bit_count();assert d==8
        bridge=-1 if (sum(i for i in range(32) if formal>>i&1)+d*(d+1)//2)&1 else 1
        for i in range(32):
            if formal>>i&1:bridge*=sign(i)
        adapter=-1 if (d*(d-1)//2)&1 else 1
        for i in range(32):
            if inp>>i&1:adapter*=metric(i if i<16 else 31-i)
        phases.add(bridge*adapter);ans[inp]=v*bridge*adapter
    assert len(ans)==len(state) and len(phases)==1
    return ans,sorted(phases)
def main():
    W=(4,1,1,1,0)
    weight_basis4=[(sym,wedge) for sym in itertools.combinations_with_replacement(range(11),4)
                   for wedge in itertools.combinations(range(11),3) if monomial_weight(sym,wedge)==W]
    assert len(weight_basis4)==4
    cols=[{key:1} for key in weight_basis4]
    blocks=[[field_step(col,r,True) for col in cols] for r in range(5)]
    rows=[[block[j].get(key,0) for j in range(4)] for block in blocks
          for key in set().union(*(set(x) for x in block))]
    rank,kernel=rank_kernel(rows,4);assert rank==3 and len(kernel)==1
    coeff=primitive(kernel[0]);seed_field={key:c for key,c in zip(weight_basis4,coeff) if c}
    assert len(seed_field)==4 and not harmonic_trace(seed_field)
    target=(3,3,3,4,4);basis={(0,)*5:[((),seed_field)]};profile=[]
    for depth in range(1,sum(target)+1):
        for counts in itertools.product(*(range(x+1) for x in target)):
            if sum(counts)!=depth:continue
            pivots={};accepted=[]
            for root in range(5):
                if not counts[root]:continue
                prior=list(counts);prior[root]-=1
                for path,st in basis.get(tuple(prior),[]):
                    nxt=field_step(st,root,False)
                    if nxt and independent(nxt,pivots):accepted.append((path+(root,),nxt))
            if accepted:basis[counts]=accepted
        profile.append(sum(len(v) for key,v in basis.items() if sum(key)==depth))
    final=basis[target];assert len(final)==103
    images=[[field_step(st,r,True) for _,st in final] for r in range(4)]
    images.append([fifth(st,field_step) for _,st in final])
    pivots={};rank_rows=[]
    for block in images:
        for key in sorted(set().union(*(set(x) for x in block))):
            row=[x.get(key,0) for x in block]
            if independent({i:v for i,v in enumerate(row) if v},pivots):rank_rows.append(row)
    rank,kernel=rank_kernel(rank_rows,len(final));assert rank==102 and len(kernel)==1
    path_coeff=primitive(kernel[0]);field=field_combine([x for _,x in final],path_coeff)
    assert field and all(not field_step(field,r,True) for r in range(4))
    assert not fifth(field,field_step)
    physical=((5,5,5,5),(0,1,2));coordinate=field.get(physical,0)
    pairing,hits=field_pair(field,physical);assert coordinate and pairing
    S=weight_basis(12,highest('30010'),half_groups(0),half_groups(16))
    T=weight_basis(24,highest('30010'),half_groups(0),half_groups(16));assert len(T)==70
    seedrows=[]
    for copy in (1,2):
        archive=ARCH/f'level12_30010_highest_weight_kernel_{copy}.i16le'
        raw=archive.read_bytes();assert len(raw)==2*len(S)
        vals=struct.unpack('<'+'h'*len(S),raw);source={m:v for m,v in zip(S,vals) if v}
        seed={m:v for m in T if (v:=coefficient(m,source,6))}
        assert seed and all(not source_step(seed,r,True) for r in range(5))
        seedrows.append((archive,seed))
    a,b=seedrows[0][1],seedrows[1][1];assert set(a)==set(b)
    key=min(a);ratio=Fraction(b[key],a[key]);assert all(Fraction(b[m],a[m])==ratio for m in a)
    state=defaultdict(int)
    for (path,_),c in zip(final,path_coeff):
        if not c:continue
        desc=a
        for root in path:desc=source_step(desc,root,False)
        for m,v in desc.items():state[m]+=c*v
    state={m:v for m,v in state.items() if v}
    assert state and all(not source_step(state,r,True) for r in range(4))
    assert not fifth(state,source_step)
    divisor=math.gcd(*state.values());state={m:v//divisor for m,v in state.items()}
    payload,phases=cuda(state)
    OUT.write_bytes(b'P06PSGH1'+struct.pack('<I',len(payload))+
                    b''.join(struct.pack('<Iq',m,v) for m,v in sorted(payload.items())))
    receipt={'schema':'p06-grade14-q5-theta24-30010-v1','passed':True,
             'E3_domain':'H4(V) tensor Lambda3(V)',
             'abstract_highest_seed':[{'sym':list(k[0]),'wedge':list(k[1]),'coefficient':v}
                                      for k,v in sorted(seed_field.items())],
             'highest_weight_space_columns':4,'highest_raising_rank':3,
             'harmonic_trace_zero':True,'path_profile':profile,
             'D5_path_count':len(final),'D5_raising_rank':rank,
             'D5_paths':[list(p) for p,_ in final],'integer_path_coefficients':path_coeff,
             'physical_coordinate':coordinate,'opposite_invariant_pairing':str(pairing),
             'pairing_hits':hits,'archive_input_sha256':[sha(x[0]) for x in seedrows],
             'archive_copy2_over_copy1':str(ratio),'theta24_highest_support':len(a),
             'D5_support':len(state),'source_divisor':divisor,'cyclic_phase':phases,
             'payload':str(OUT.relative_to(ROOT)),'payload_sha256':sha(OUT),
             'scope':'Unique H4-Lambda3 30010 regular source, nonzero longitudinal physical projection, exact D5 and cyclic payload. No C_sigma, Fhat or null selector claim.'}
    REPORT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(REPORT),len(state),pairing,ratio)
if __name__=='__main__':main()
