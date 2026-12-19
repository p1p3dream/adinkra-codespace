#!/usr/bin/env python3
"""Indexed exact raw target-weight screen on grade12 h11 lower s³N4 corrections."""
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

import p06_grade24_h3_type768_highest_gate as spin
import p06_grade24_h3_type768_physical_source as physical
import p06_selector_split_to_unit_physical_adapter_audit as adapter
import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_n1_44_left576_128_source_screen as metric_api
import p06_selector_split_to_unit_fock_adapter as rotor_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
TARGET=(3,3,3,1)
ZERO=(Fraction(0),Fraction(0))

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def add(x,y):return x[0]+y[0],x[1]+y[1]
def mul(x,y):return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def scale(x,k):return x[0]*k,x[1]*k

@lru_cache(maxsize=250000)
def radial_w4(quad,state):
    """Exact antisymmetrized four-charge Clifford word, normalized by 4!."""
    output=defaultdict(int)
    for permutation in itertools.permutations(quad):
        parity=invert_sign(permutation)
        target=state
        coefficient=parity
        for generator in reversed(permutation):
            step,target=split.prime_act(generator,target)
            coefficient*=step
            if not coefficient:break
        if coefficient:output[target]+=coefficient
    assert all(value%24==0 for value in output.values())
    return tuple((r,value//24) for r,value in output.items() if value)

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
    parser.add_argument('--row',type=int,choices=(3,4,5),required=True)
    parser.add_argument('--max',type=int,default=100000)
    args=parser.parse_args()
    output_path=BASE/f'actual-image-curvature-fourform-grade12-h11-lower-n4-indexed-row{args.row}.json'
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
    rows={3:(2452,1641,2454,-1),4:(46241,45673,27058,1),
          5:(6169,5739,10647,1)}
    summaries=[]
    for unit_input,unit_output,partner,partner_sign in (rows[args.row],):
        inv=inverse_api.inverse_phys(unit_input,rotor)
        basis_cache={};left_cache={};right_cache={};functional_cache={}
        def basis_row(a,R):
            key=(a,R)
            if key not in basis_cache:
                basis=adapter.physical_basis(a,R,rotor)
                basis_cache[key]=660*(basis.get(unit_output,0)+partner_sign*basis.get(partner,0))
            return basis_cache[key]
        def left_row(l,R):
            key=(l,R)
            if key not in left_cache:
                acc=ZERO
                for a,z in join[l].items():
                    b=basis_row(a,R)
                    if b:acc=add(acc,scale(z,b))
                left_cache[key]=acc
            return left_cache[key]
        def right_row(r,a):
            key=(r,a)
            if key not in right_cache:
                z=join[r].get(a^255,(0,0))
                right_cache[key]=scale(z,-1 if (a&0xaa).bit_count()%2 else 1)
            return right_cache[key]
        def functional(quad,l,r):
            key=(quad,l,r)
            if key not in functional_cache:
                acc=ZERO
                for (a,R),coefficient in inv.items():
                    y=right_row(r,a)
                    if y==ZERO:continue
                    for Rout,step in radial_w4(quad,R):
                        z=left_row(l,Rout)
                        if z!=ZERO:
                            acc=add(acc,scale(mul(y,z),coefficient*step))
                functional_cache[key]=acc
            return functional_cache[key]
        for left_type,right_type in [('44','128'),('84','128'),('128','44'),('128','84')]:
            sector=(left_type,right_type);scanned=0;witness=None
            right_by_weight=defaultdict(list)
            for right in shapes[right_type]:
                right_by_weight[shape_weight(right_type,right)].append(right)
            for left in shapes[left_type]:
                if witness or scanned>=args.max:break
                lw=shape_weight(left_type,left)
                for quad in itertools.combinations(range(16),4):
                    if witness or scanned>=args.max:break
                    qw=tuple(sum(spin.sw(x)[i] for x in quad) for i in range(4))
                    wanted=tuple(TARGET[i]-lw[i]-qw[i] for i in range(4))
                    for right in right_by_weight.get(wanted,()):
                        assert weight(sector,(left,right),quad)==TARGET
                        scanned+=1
                        lp=physical_values(left_type,left);rp=physical_values(right_type,right)
                        acc=ZERO
                        for l,x in lp.items():
                            for r,y in rp.items():
                                acc=add(acc,mul(mul(x,y),functional(quad,l,r)))
                        acc=scale(acc,phase[quad[0]]*phase[quad[1]]*phase[quad[2]]*phase[quad[3]])
                        if acc!=ZERO:
                            witness={'left_abstract':list(left),'radical_quadruple':list(quad),
                                     'right_abstract':list(right),
                                     'exact_row':[str(acc[0]),str(acc[1])],
                                     'left_physical_support':len(lp),'right_physical_support':len(rp)}
                            break
                        if scanned>=args.max:break
                    if scanned>=args.max:break
            summaries.append({'unit_input':unit_input,'unit_output':unit_output,
                              'sector':f'{left_type}x{right_type}',
                              'target_weight_columns_scanned_until_first_hit':scanned,
                              'first_nonzero_raw_weight_basis':witness})
            print(unit_input,left_type,right_type,scanned,bool(witness),flush=True)
        # Distinct unrestricted physical-tensor control: the selected Fhat row
        # must be nonzero somewhere, even though the target-weight source row vanishes.
        candidate_labels=set(rotor_api.candidate_split_labels(unit_output))
        candidate_labels.update(rotor_api.candidate_split_labels(partner))
        active_output={a for a,R in candidate_labels if basis_row(a,R)}
        active_input={a for a,R in inv}
        left_candidates=[l for l in range(256) if active_output.intersection(join[l])]
        right_candidates=[r for r in range(256)
                          if any((a^255) in join[r] for a in active_input)]
        unrestricted=None
        prefix_path=BASE/f'actual-image-curvature-fourform-grade12-h11-lower-n4-indexed-row{args.row}-prefix1000.json'
        if args.max>1000 and prefix_path.exists():
            prefix=json.loads(prefix_path.read_text())
            prior=next(x['unrestricted_physical_tensor_positive_control']
                       for x in prefix['entries'] if 'unrestricted_physical_tensor_positive_control' in x)
            value=functional(tuple(prior['radical_quadruple']),prior['left_physical'],prior['right_physical'])
            assert [str(value[0]),str(value[1])]==prior['exact_row'] and value!=ZERO
            unrestricted=prior
        else:
            for quad in itertools.combinations(range(16),4):
                if unrestricted:break
                for l in left_candidates:
                    if unrestricted:break
                    for r in right_candidates:
                        value=functional(quad,l,r)
                        if value!=ZERO:
                            unrestricted={'radical_quadruple':list(quad),'left_physical':l,
                                          'right_physical':r,'exact_row':[str(value[0]),str(value[1])]}
                            break
        assert unrestricted is not None
        summaries.append({'unit_input':unit_input,'unit_output':unit_output,
                          'unrestricted_physical_tensor_positive_control':unrestricted})
    expected=[13286,25932,13286,25932]
    full_scan=all(e['target_weight_columns_scanned_until_first_hit']==n and
                  e['first_nonzero_raw_weight_basis'] is None
                  for e,n in zip((x for x in summaries if 'sector' in x),expected))
    receipt={'schema':'p06-grade12-h11-lower-n4-indexed-row-v1','passed':True,
             'entries':summaries,
             'row':args.row,'max_columns_per_sector':args.max,
             'full_raw_target_weight_basis_zero':full_scan,
             'scope':'Indexed exact selected-row screen on up to the requested cap of raw target-weight columns per sector for ambient s³N4 at grade12 h11. A nonzero raw vector only defeats the universal vanishing shortcut; a complete zero scan covers every highest type768 N4 correction. C_sigma and null-lattice membership are not assumed.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (physical.JOIN,physical.PHYS,physical.REPS,split.JOIN)}}
    output_path.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(output_path))

if __name__=='__main__':main()
