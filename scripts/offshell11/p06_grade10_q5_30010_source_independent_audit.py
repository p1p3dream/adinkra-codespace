#!/usr/bin/env python3
"""Independent archived-source and field-path replay for grade-ten q5 30010."""
from __future__ import annotations

from collections import Counter,defaultdict
from pathlib import Path
import hashlib
import json
import math
import struct
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts'))
P06=ROOT/'docs/11d-offshell-work/P06'
OUT=P06/'actual-image-curvature-fourform-grade10-q5-theta20-30010-source-independent-audit.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p,magic):
    raw=p.read_bytes();assert raw[:8]==magic
    n,=struct.unpack_from('<I',raw,8);assert len(raw)==12+12*n
    return dict(struct.unpack_from('<Iq',raw,12+12*i) for i in range(n))

def descend(seed,paths,coefficients,step):
    uses=Counter(tuple(path[:depth]) for path in paths for depth in range(1,len(path)+1))
    cache={():seed};result=defaultdict(int)
    for path,coef in zip(paths,coefficients):
        prefix=()
        for root in path:
            nxt=prefix+(root,)
            if nxt not in cache:cache[nxt]=step(cache[prefix],root,False)
            prefix=nxt
        if coef:
            for key,value in cache[prefix].items():result[key]+=coef*value
        for depth in range(len(path),0,-1):
            p=path[:depth];uses[p]-=1
            if uses[p]==0:cache.pop(p,None)
    return {k:v for k,v in result.items() if v}

def main():
    from generate_level18_direct_kernels import half_groups,highest,weight_basis
    from p06_grade18_hook_highest_seeds import coefficient
    from p06_grade18_q4_20010_longitudinal_export import field_step,field_pair
    from p06_psi_gamma_traceless_highest import source_step
    old_path=P06/'actual-image-curvature-fourform-grade14-q5-theta24-30010-source.json'
    primary_path=P06/'actual-image-curvature-fourform-grade10-q5-theta20-30010-copies.json'
    old,primary=[json.loads(p.read_text()) for p in (old_path,primary_path)]
    paths=[tuple(x) for x in old['D5_paths']]
    coeffs=old['integer_path_coefficients']
    assert len(paths)==len(coeffs)==103
    field_seed={(tuple(x['sym']),tuple(x['wedge'])):x['coefficient']
                for x in old['abstract_highest_seed']}
    field=descend(field_seed,paths,coeffs,field_step)
    physical=((5,5,5,5),(0,1,2))
    pairing,_=field_pair(field,physical)
    assert field[physical]==672 and str(pairing)=='84'
    basis12=weight_basis(12,highest('30010'),half_groups(0),half_groups(16))
    basis20=weight_basis(20,highest('30010'),half_groups(0),half_groups(16))
    assert len(basis12)==len(basis20)==3918
    inputs=[old_path,primary_path]
    reports=[];states=[]
    for entry in primary['entries']:
        copy=entry['copy']
        archive=ROOT/f'data/eleven_dimensional_spinor_bridge/level12_30010_highest_weight_kernel_{copy}.i16le'
        values=struct.unpack('<'+'h'*len(basis12),archive.read_bytes())
        source={m:v for m,v in zip(basis12,values) if v}
        assert all(not source_step(source,r,True) for r in range(5))
        seed={m:v for m in basis20 if (v:=coefficient(m,source,4))}
        divisor=math.gcd(*seed.values())
        seed={m:v//divisor for m,v in seed.items()}
        assert all(not source_step(seed,r,True) for r in range(5))
        image=descend(seed,paths,coeffs,source_step)
        gcd=math.gcd(*image.values())
        image={m:v//gcd for m,v in image.items()}
        positive_path=ROOT/entry['positive_D5']
        assert image==read(positive_path,b'P06G10L1')
        assert len(image)==entry['D5_support']
        states.append(image)
        inputs.extend((archive,positive_path))
        reports.append({'copy':copy,'archive_support':len(source),
                        'theta20_seed_support':len(seed),'seed_divisor':divisor,
                        'positive_support':len(image),'positive_divisor':gcd,
                        'all_positive_masks_equal':True})
        print(copy,len(image),flush=True)
    assert set(states[0])!=set(states[1])
    receipt={'schema':'p06-grade10-q5-30010-source-independent-audit-v1','passed':True,
             'field_physical_coordinate':field[physical],
             'field_opposite_pairing':str(pairing),
             'theta12_weight_columns':len(basis12),'theta20_weight_columns':len(basis20),
             'entries':reports,'two_copy_supports_independent':True,
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in inputs},
             'scope':'Exact archive theta12 highest, Lefschetz L4 theta20 seeds, 103-path D5 positive descendants for both copies, field physical pairing and copy independence. Cyclic/formal/h2 jets are independently audited in a separate receipt. No selector beyond selected target gate.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))

if __name__=='__main__':main()
