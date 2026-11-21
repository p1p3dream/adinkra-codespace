#!/usr/bin/env python3
"""Batched indexed exact N7 raw-weight screen on three corrected grade-ten h8 rows."""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import struct
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np
import p06_grade24_h3_f1_probe as fock

import p06_grade24_h3_type768_highest_gate as spin
import p06_grade24_h3_type768_physical_source as physical
import p06_selector_split_to_unit_physical_adapter_audit as adapter
import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_n1_44_left576_128_source_screen as metric_api
import p06_selector_split_to_unit_fock_adapter as rotor_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
from p06_selector_n6_radial_wedge_independent_audit import wedge as radial_w5

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
TARGET=(3,3,3,1)
ZERO=(Fraction(0),Fraction(0))

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def add(x,y):return x[0]+y[0],x[1]+y[1]
def mul(x,y):return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def scale(x,k):return x[0]*k,x[1]*k

def invert_sign(items):
    return -1 if sum(items[i]>items[j] for i in range(len(items)) for j in range(i+1,len(items)))%2 else 1

def weight(kind,shape,radial):
    left_shape,right_shape=shape
    if kind[0]=='128':left=(left_shape[0],);leftspin=left_shape[1]
    else:left=left_shape;leftspin=None
    if kind[1]=='128':right=(right_shape[0],);rightspin=right_shape[1]
    else:right=right_shape;rightspin=None
    return tuple(sum(spin.vw(v)[i] for v in (*left,*right))
                 +sum(spin.sw(s)[i] for s in radial)
                 +(spin.sw(leftspin)[i] if leftspin is not None else 0)
                 +(spin.sw(rightspin)[i] if rightspin is not None else 0)
                 for i in range(4))

def shape_weight(kind,shape):
    vectors=shape[:1] if kind=='128' else shape
    result=[sum(spin.vw(v)[i] for v in vectors) for i in range(4)]
    if kind=='128':
        result=[result[i]+spin.sw(shape[1])[i] for i in range(4)]
    return tuple(result)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--max',type=int,default=500000)
    args=parser.parse_args()
    output_path=BASE/'actual-image-curvature-fourform-grade10-corrected3-h8-n7-three-row-indexed-v1.json'
    phase=json.loads((BASE/'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())['abstract_spinor_phase_from_physical']
    invflat=np.array(struct.unpack_from('<2048q',physical.JOIN.read_bytes(),176),dtype=np.int64).reshape(32,32,2)
    spin_inverse=invflat[:,:,0]+1j*invflat[:,:,1]
    _,join=split.read_join()
    rotor=rotor_api.load_h()
    triples={t:i for i,t in enumerate(itertools.combinations(range(9),3))}
    pairs=metric_api.pair_index()
    @lru_cache(maxsize=None)
    def physical_values(kind,shape):
        if kind=='84':
            result=defaultdict(complex)
            for choices in itertools.product(*(physical.vector_numerators(v) for v in shape)):
                axes=[v for v,_ in choices]
                if len(set(axes))<3:continue
                coeff=invert_sign(axes)
                for _,x in choices:coeff*=x
                result[44+triples[tuple(sorted(axes))]]+=coeff
            return {i:physical.gaussian(x) for i,x in result.items() if x}
        if kind=='44':
            result=defaultdict(complex)
            for (a,x),(b,y) in itertools.product(*(physical.vector_numerators(v) for v in shape)):
                key=tuple(sorted((a,b)))
                if 0<=key[0]<=key[1]<9 and key in pairs:
                    result[pairs[key]]+=(2 if a==b else 1)*x*y
            return {i:physical.gaussian(x) for i,x in result.items() if x}
        v,a=shape;result=defaultdict(complex)
        for j,x in physical.vector_numerators(v):
            if j>=8:continue
            for alpha in range(16):
                z=spin_inverse[16+alpha,a]
                if z:result[128+j*16+alpha]+=phase[a]*x*z
        return {i:physical.gaussian(x) for i,x in result.items() if x}
    shapes={'44':list(itertools.combinations_with_replacement(range(9),2)),
            '84':list(itertools.combinations(range(9),3)),
            '128':list(itertools.product(range(9),range(16)))}
    rows=[(0,296),(1,3),(1,282)]
    states,starts,sizes,offsets,pbw=fock.load_pbw()
    state_inverse={state:i for i,state in enumerate(states)}
    def pbw_reverse(output):
        target=state_inverse[output]
        result={}
        for index,state in enumerate(states):
            j=target-starts[index]
            if 0<=j<sizes[index]:
                raw=pbw[offsets[index]+j]
                assert raw%256==0
                factor=raw//256+(660 if index==target else 0)
                if factor:result[state]=factor
        return result
    summaries=[]
    funcs=[]
    for unit_input,unit_output in rows:
        reverse=pbw_reverse(unit_output)
        inv=inverse_api.inverse_phys(unit_input,rotor)
        basis_cache={};left_cache={};right_cache={};functional_cache={}
        def basis_row(a,R,_cache=basis_cache,_reverse=reverse):
            key=(a,R)
            if key not in _cache:
                basis=adapter.physical_basis(a,R,rotor)
                _cache[key]=sum(coef*basis.get(state,0) for state,coef in _reverse.items())
            return _cache[key]
        def left_row(l,R,_cache=left_cache,_basis_row=basis_row):
            key=(l,R)
            if key not in _cache:
                acc=ZERO
                for a,z in join[l].items():
                    b=_basis_row(a,R)
                    if b:acc=add(acc,scale(z,b))
                _cache[key]=acc
            return _cache[key]
        def right_row(r,a,_cache=right_cache):
            key=(r,a)
            if key not in _cache:
                z=join[r].get(a^255,(0,0))
                _cache[key]=scale(z,-1 if (a&0xaa).bit_count()%2 else 1)
            return _cache[key]
        def functional(quintuple,l,r,_cache=functional_cache,_inv=inv,_right_row=right_row,_left_row=left_row):
            key=(quintuple,l,r)
            if key not in _cache:
                acc=ZERO
                for (a,R),coefficient in _inv.items():
                    y=_right_row(r,a)
                    if y==ZERO:continue
                    for Rout,step in radial_w5(quintuple,R):
                        z=_left_row(l,Rout)
                        if z!=ZERO:
                            acc=add(acc,scale(mul(y,z),coefficient*step*(-1 if a.bit_count() & 1 else 1)))
                _cache[key]=acc
            return _cache[key]
        funcs.append(functional)
    for left_type,right_type in [('44','44'),('44','84'),('84','44'),('84','84'),('128','128')]:
        sector=(left_type,right_type);scanned=0;witness=None
        right_by_weight=defaultdict(list)
        for right in shapes[right_type]:
            right_by_weight[shape_weight(right_type,right)].append(right)
        for left in shapes[left_type]:
            if witness or scanned>=args.max:break
            lw=shape_weight(left_type,left)
            for quintuple in itertools.combinations(range(16),7):
                if witness or scanned>=args.max:break
                qw=tuple(sum(spin.sw(x)[i] for x in quintuple) for i in range(4))
                wanted=tuple(TARGET[i]-lw[i]-qw[i] for i in range(4))
                for right in right_by_weight.get(wanted,()):
                    assert weight(sector,(left,right),quintuple)==TARGET
                    scanned+=1
                    lp=physical_values(left_type,left);rp=physical_values(right_type,right)
                    accs=[ZERO for _ in funcs]
                    for l,x in lp.items():
                        for r,y in rp.items():
                            xy=mul(x,y)
                            for i,func in enumerate(funcs):
                                accs[i]=add(accs[i],mul(xy,func(quintuple,l,r)))
                    multiplier=1
                    for spinor in quintuple:multiplier*=phase[spinor]
                    accs=[scale(acc,multiplier) for acc in accs]
                    if any(acc!=ZERO for acc in accs):
                        witness={'left_abstract':list(left),'radical_quintuple':list(quintuple),
                                 'right_abstract':list(right),
                                 'exact_rows':[[str(z) for z in acc] for acc in accs],
                                 'left_physical_support':len(lp),'right_physical_support':len(rp)}
                        break
                    if scanned>=args.max:break
                if scanned>=args.max:break
        summaries.append({'sector':f'{left_type}x{right_type}',
                          'target_weight_columns_scanned_until_first_hit':scanned,
                          'first_nonzero_raw_weight_basis':witness})
        print(left_type,right_type,scanned,bool(witness),flush=True)
    expected=[24770,47835,47835,91077,266226]
    full_scan=all(e['first_nonzero_raw_weight_basis'] is None and
                  e['target_weight_columns_scanned_until_first_hit']==expected[i]
                  for i,e in enumerate(summaries))
    receipt={'schema':'p06-grade10-corrected3-h8-n7-three-row-indexed-v1','passed':True,
             'entries':summaries,'selected_rows':[[a,b] for a,b in rows],
             'max_columns_per_sector':args.max,
             'expected_sector_counts':expected,
             'full_raw_target_weight_basis_zero':full_scan,
             'scope':'Batched exact stop-on-first-hit N7 raw type768 target-weight scan on three corrected grade10 h8 literal rows, with complete PBW reverse on every output. Full zero requires exact sector counts and unrestricted positive controls. Lower sN3/s^2N1 and selector are separate.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (physical.JOIN,physical.PHYS,physical.REPS,split.JOIN,fock.PBW)}}
    output_path.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(output_path))

if __name__=='__main__':main()
