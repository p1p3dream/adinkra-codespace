#!/usr/bin/env python3
"""Exact theta26 20010 longitudinal D5 120 source and field projection."""
import hashlib
import itertools
import json
import math
import struct
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from p06_psi_gamma_traceless_highest import WEIGHTS,source_step
from p06_grade20_q3_20100_pbw_paths import independent
from p06_grade20_q3_20100_longitudinal_export import rank_kernel
from p06_grade20_q3_field_pairing_independent_audit import gram,determinant

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
SEEDS=P06/'actual-image-curvature-fourform-grade18-hook-highest-seeds.json'
OUT=P06/'actual-image-curvature-fourform-grade18-q4-theta26-20010-longitudinal.bin'
RECEIPT=P06/'actual-image-curvature-fourform-grade18-q4-theta26-20010-longitudinal.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def add(a,b,scale=1):
    out=defaultdict(int)
    for k,v in a.items():out[k]+=v
    for k,v in b.items():out[k]+=scale*v
    return {k:v for k,v in out.items() if v}
def fifth(state,action):
    e4=lambda x:action(x,3,True)
    e5=lambda x:action(x,4,True)
    return add(add(e5(e5(e4(state))),e5(e4(e5(state))),-2),e4(e5(e5(state))))
V=(1,2,3,4,5,0,-5,-4,-3,-2,-1)
def field_step(state,root,raising=False):
    out=defaultdict(int);k=root+1
    def moved(value):
        if root<4:
            if raising:
                if value==k+1:return k,1
                if value==-k:return -(k+1),-1
            else:
                if value==k:return k+1,1
                if value==-(k+1):return -k,-1
        elif raising:
            if value==0:return 5,2
            if value==-5:return 0,-1
        else:
            if value==5:return 0,1
            if value==0:return -5,-2
    for (sym,wedge),coef in state.items():
        for j,index in enumerate(sym):
            mv=moved(V[index])
            if mv:
                nxt=list(sym);nxt[j]=V.index(mv[0]);out[(tuple(sorted(nxt)),wedge)]+=coef*mv[1]
        for j,index in enumerate(wedge):
            mv=moved(V[index])
            if mv:
                nxt=list(wedge);nxt[j]=V.index(mv[0])
                if len(set(nxt))<len(wedge):continue
                sign=-1 if sum(nxt[a]>nxt[b] for a in range(len(wedge)) for b in range(a+1,len(wedge)))%2 else 1
                out[(sym,tuple(sorted(nxt)))]+=coef*mv[1]*sign
    return {k:v for k,v in out.items() if v}
def field_combine(states,coefficients):
    out=defaultdict(int)
    for state,coefficient in zip(states,coefficients):
        for key,value in state.items():out[key]+=coefficient*value
    return {k:v for k,v in out.items() if v}
def field_weyl(state):
    out=defaultdict(int)
    for (sym,wedge),value in state.items():
        new_sym=[10-i for i in sym];new_wedge=[10-i for i in wedge]
        sign=(-1)**sum(i==5 for i in sym+wedge)
        sign*=(-1)**sum(new_wedge[i]>new_wedge[j] for i in range(len(wedge)) for j in range(i+1,len(wedge)))
        out[(tuple(sorted(new_sym)),tuple(sorted(new_wedge)))]+=sign*value
    return {k:v for k,v in out.items() if v}
def field_pair(field,physical):
    raw_sym,raw_wedge=physical
    total=Fraction(0);hits=[]
    for (sym,wedge),value in field_weyl(field).items():
        if sym!=raw_sym:continue
        form_det=determinant([[gram(i,j) for j in wedge] for i in raw_wedge])
        if form_det:
            total+=value*form_det;hits.append([list(sym),list(wedge),value,str(form_det)])
    return total,hits

def main():
    record=json.loads(SEEDS.read_text())
    item=next(x for x in record['seeds'] if x['label']=='20010')
    seedfile=ROOT/item['payload'];raw=seedfile.read_bytes()
    assert raw[:8]==b'P06G18H1' and sha(seedfile)==item['payload_sha256']
    count,=struct.unpack_from('<I',raw,8)
    seed=dict(struct.unpack_from('<Iq',raw,12+12*i) for i in range(count))
    assert count==34 and all(not source_step(seed,r,True) for r in range(5))
    target=(2,2,2,3,3)
    basis={(0,)*5:[((),seed)]};profile=[]
    for depth in range(1,sum(target)+1):
        for counts in itertools.product(*(range(x+1) for x in target)):
            if sum(counts)!=depth:continue
            pivots={};accepted=[]
            for root in range(5):
                if not counts[root]:continue
                prior=list(counts);prior[root]-=1
                for path,state in basis.get(tuple(prior),[]):
                    next_state=source_step(state,root,False)
                    if next_state and independent(next_state,pivots):accepted.append((path+(root,),next_state))
            if accepted:basis[counts]=accepted
        profile.append(sum(len(v) for k,v in basis.items() if sum(k)==depth))
    final=basis[target]
    assert len(final)==29
    images=[]
    for root in range(4):images.append([source_step(s,root,True) for _,s in final])
    images.append([fifth(s,source_step) for _,s in final])
    # Pick an independent row basis modulo a safe prime, then solve over Q.
    pivot_rows={};rows=[]
    for block in images:
        for mask in sorted(set().union(*(set(s) for s in block))):
            row=[s.get(mask,0) for s in block]
            if independent({j:v for j,v in enumerate(row) if v},pivot_rows):rows.append(row)
    rank,kernel=rank_kernel(rows,len(final))
    assert rank==28 and len(kernel)==1
    den=math.lcm(*(v.denominator for v in kernel[0]))
    coeff=[int(v*den) for v in kernel[0]]
    gcd=math.gcd(*coeff);coeff=[v//gcd for v in coeff]
    assert all(sum(c*s.get(mask,0) for c,s in zip(coeff,block))==0
               for block in images for mask in set().union(*(set(s) for s in block)))
    state=defaultdict(int)
    for c,(_,col) in zip(coeff,final):
        for mask,v in col.items():state[mask]+=c*v
    state={mask:v for mask,v in state.items() if v}
    assert state and all(not source_step(state,r,True) for r in range(4)) and not fifth(state,source_step)
    assert all(mask.bit_count()==26 and tuple(sum(WEIGHTS[i][a] for i in range(32) if mask>>i&1)
                         for a in range(5))==(2,2,2,0,0) for mask in state)
    g=math.gcd(*state.values());state={mask:v//g for mask,v in state.items()}
    # Regular T=U o i_p has U in H^3(V) tensor Lambda^3(V), not
    # Sym^2(V) tensor Lambda^4(V). This is the unique B5 20010 highest
    # line in that correctly typed U domain.
    weight_basis=[((0,0,0),(1,2,3)),((0,0,1),(0,2,3)),
                  ((0,0,2),(0,1,3)),((0,0,3),(0,1,2))]
    abstract={key:sgn for key,sgn in zip(weight_basis,(1,-1,1,-1))}
    assert all(not field_step(abstract,r,True) for r in range(5))
    field_columns=[]
    for path,_ in final:
        f=abstract
        for root in path:f=field_step(f,root,False)
        field_columns.append(f)
    field=field_combine(field_columns,coeff)
    assert field and all(not field_step(field,r,True) for r in range(4)) and not fifth(field,field_step)
    physical=((5,5,5),(0,1,2))
    coordinate=field.get(physical,0)
    pairing,hits=field_pair(field,physical)
    assert coordinate and pairing
    payload=bytearray(b'P06G18L1'+struct.pack('<I',len(state)))
    for mask,value in sorted(state.items()):payload.extend(struct.pack('<Iq',mask,value))
    OUT.write_bytes(payload)
    report={'schema':'p06-grade18-q4-theta26-20010-longitudinal-v1','passed':True,
            'source_seed_sha256':sha(seedfile),'path_profile':profile,
            'path_count':len(final),'final_paths':[list(path) for path,_ in final],
            'raising_rank':rank,'integer_path_coefficients':coeff,
            'source_support':len(state),'source_max_abs':max(map(abs,state.values())),
            'source_first':list(min(state.items())),'five_d5_raising_checks':True,
            'abstract_physical_coordinate':coordinate,
            'abstract_opposite_invariant_pairing':str(pairing),'pairing_hits':hits,
            'regular_source_domain':'H^3(V) tensor Lambda^3(V); T(A)=U(p,i_p A)',
            'physical_q4_note':'The nonzero invariant pairing is for z^3 tensor (v1 wedge v2 wedge v3) in the correctly typed regular U domain.',
            'payload':str(OUT.relative_to(ROOT)),'payload_sha256':sha(OUT),
            'input_sha256':{str(SEEDS.relative_to(ROOT)):sha(SEEDS)},
            'regular_q4_typing_valid':True,
            'scope':'Unique theta26 20010 D5 120 source and nonzero physical longitudinal projection through U o i_p. Overall Hom scale free; C_sigma/Fhat untested.'}
    RECEIPT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(RECEIPT,sha(RECEIPT),len(state),pairing)
if __name__=='__main__':main()
