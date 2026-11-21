#!/usr/bin/env python3
"""Three regular q4 theta20 20010 copies from archived Lefschetz seeds."""
from __future__ import annotations

import hashlib
import json
import math
import struct
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from p06_grade12_cyclic_generic import to_cuda
from p06_grade18_hook_highest_seeds import coefficient
from p06_grade20_q3_20100_longitudinal_export import fifth
from p06_grade20_q3_20100_cyclic_payload import weight
from p06_psi_gamma_traceless_highest import source_step

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts'))
from generate_level18_direct_kernels import half_groups,highest,weight_basis

P06=ROOT/'docs/11d-offshell-work/P06'
ARCHIVE=ROOT/'data/eleven_dimensional_spinor_bridge'
PATHS=P06/'actual-image-curvature-fourform-grade18-q4-theta26-20010-longitudinal.json'
FIELD=P06/'actual-image-curvature-fourform-grade18-hook-regular-field-independent-audit.json'
OUT=P06/'actual-image-curvature-fourform-grade12-q4-theta20-20010-copies.json'


def sha(path:Path)->str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank3_minor(states:list[dict[int,int]])->list[int]:
    masks=sorted(set().union(*(set(s) for s in states)))
    first=None;second=None
    for mask in masks:
        row=tuple(s.get(mask,0) for s in states)
        if first is None:
            if any(row):first=(mask,row)
            continue
        if second is None:
            a=first[1];cross=(a[1]*row[2]-a[2]*row[1],
                              a[2]*row[0]-a[0]*row[2],
                              a[0]*row[1]-a[1]*row[0])
            if any(cross):second=(mask,row,cross)
            continue
        det=sum(x*y for x,y in zip(second[2],row))
        if det:return [first[0],second[0],mask,det]
    raise AssertionError('three copies not independent')


def main()->None:
    path_receipt=json.loads(PATHS.read_text())
    field=json.loads(FIELD.read_text())
    assert path_receipt['passed'] and field['passed']
    assert field['q4_20010']['opposite_invariant_pairing']=='21'
    paths=[tuple(x) for x in path_receipt['final_paths']]
    coeffs=path_receipt['integer_path_coefficients']
    assert len(paths)==len(coeffs)==29
    source_basis=weight_basis(18,highest('20010'),half_groups(0),half_groups(16))
    target_basis=weight_basis(20,highest('20010'),half_groups(0),half_groups(16))
    assert len(source_basis)==47096 and len(target_basis)==22150
    entries=[];seeds=[];states=[]
    for copy in range(1,5):
        archive=ARCHIVE/f'level18_20010_highest_weight_kernel_{copy}.i32le'
        raw=archive.read_bytes();assert len(raw)==4*len(source_basis)
        values=struct.unpack('<'+'i'*len(source_basis),raw)
        source={m:int(v) for m,v in zip(source_basis,values) if v}
        seed={m:v for m in target_basis if (v:=coefficient(m,source,1))}
        assert seed and all(not source_step(seed,r,True) for r in range(5))
        seeds.append(seed)
        if copy==4:
            anchor=seeds[2]
            assert set(seed)==set(anchor)
            key=min(anchor);ratio=Fraction(seed[key],anchor[key])
            assert all(Fraction(seed[m],anchor[m])==ratio for m in anchor)
            entries.append({'copy':4,'archive_sha256':sha(archive),
                            'theta20_seed_support':len(seed),
                            'proportional_to_copy3':str(ratio),'emitted':False})
            continue
        divisor=math.gcd(*seed.values())
        seed={m:v//divisor for m,v in seed.items()}
        state=defaultdict(int)
        for path,c in zip(paths,coeffs):
            if not c:continue
            descendant=seed
            for root in path:descendant=source_step(descendant,root,False)
            for mask,value in descendant.items():state[mask]+=c*value
        state={m:v for m,v in state.items() if v}
        assert state and all(not source_step(state,r,True) for r in range(4))
        assert not fifth(state)
        assert all(weight(m)==(2,2,2,0,0) and m.bit_count()==20 for m in state)
        gcd=math.gcd(*state.values())
        state={m:v//gcd for m,v in state.items()}
        states.append(state)
        positive=P06/f'actual-image-curvature-fourform-grade12-q4-theta20-20010-copy{copy}-positive-D5.bin'
        positive.write_bytes(b'P06G12L1'+struct.pack('<I',len(state))+
                             b''.join(struct.pack('<Iq',m,v) for m,v in sorted(state.items())))
        payload,phases=to_cuda(state,20)
        path=P06/f'actual-image-curvature-fourform-grade12-q4-theta20-20010-copy{copy}-longitudinal.bin'
        path.write_bytes(b'P06PSGH1'+struct.pack('<I',len(payload))+
                         b''.join(struct.pack('<Iq',m,v) for m,v in sorted(payload.items())))
        entries.append({'copy':copy,'archive':str(archive.relative_to(ROOT)),
                        'archive_sha256':sha(archive),'theta20_seed_support':len(seed),
                        'seed_divisor':divisor,'D5_support':len(state),
                        'D5_divisor':gcd,'five_D5_raising_checks':True,
                        'cyclic_phase':phases,'formal_degree':12,
                        'positive_D5':str(positive.relative_to(ROOT)),
                        'positive_D5_sha256':sha(positive),
                        'payload':str(path.relative_to(ROOT)),
                        'payload_sha256':sha(path),'emitted':True})
        print('copy',copy,len(state),flush=True)
    assert len(states)==3
    minor=rank3_minor(states)
    receipt={'schema':'p06-grade12-q4-theta20-20010-three-copy-v1','passed':True,
             'regular_source_domain':'H³(V) tensor Lambda³(V)',
             'physical_E3_opposite_pairing':'21','physical_field_reference_sha256':sha(FIELD),
             'D5_path_count':len(paths),'D5_path_sha256':sha(PATHS),
             'source_weight_basis_columns':len(source_basis),
             'target_weight_basis_columns':len(target_basis),
             'independence_minor':minor,'entries':entries,
             'scope':'Three independent theta20 20010 regular D5 longitudinal target lines, with archived copy4 proportional to copy3. Free Hom scales. No C_sigma, Fhat or selector.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),minor)


if __name__=='__main__':main()
