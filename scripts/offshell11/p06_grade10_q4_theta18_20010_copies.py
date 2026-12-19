#!/usr/bin/env python3
"""Four primitive grade10 q4 theta18 20010 longitudinal source copies."""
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
OUT=P06/'actual-image-curvature-fourform-grade10-q4-theta18-20010-copies.json'


def sha(path:Path)->str:return hashlib.sha256(path.read_bytes()).hexdigest()


def main()->None:
    prior,field=[json.loads(p.read_text()) for p in (PATHS,FIELD)]
    assert prior['passed'] and field['passed']
    assert field['q4_20010']['opposite_invariant_pairing']=='21'
    paths=[tuple(x) for x in prior['final_paths']]
    coeffs=prior['integer_path_coefficients']
    assert len(paths)==len(coeffs)==29
    basis=weight_basis(18,highest('20010'),half_groups(0),half_groups(16))
    assert len(basis)==47096
    entries=[];states=[]
    for copy in range(1,5):
        archive=ARCHIVE/f'level18_20010_highest_weight_kernel_{copy}.i32le'
        blob=archive.read_bytes();assert len(blob)==4*len(basis)
        values=struct.unpack('<'+'i'*len(basis),blob)
        seed={mask:int(value) for mask,value in zip(basis,values) if value}
        assert seed and all(not source_step(seed,root,True) for root in range(5))
        state=defaultdict(int)
        for path,c in zip(paths,coeffs):
            if not c:continue
            descendant=seed
            for root in path:descendant=source_step(descendant,root,False)
            for mask,value in descendant.items():state[mask]+=c*value
        state={mask:value for mask,value in state.items() if value}
        assert state and all(not source_step(state,root,True) for root in range(4))
        assert not fifth(state)
        assert all(weight(mask)==(2,2,2,0,0) and mask.bit_count()==18 for mask in state)
        divisor=math.gcd(*state.values())
        state={mask:value//divisor for mask,value in state.items()}
        states.append(state)
        positive=P06/f'actual-image-curvature-fourform-grade10-q4-theta18-20010-copy{copy}-positive-D5.bin'
        positive.write_bytes(b'P06G10L1'+struct.pack('<I',len(state))+
                             b''.join(struct.pack('<Iq',mask,value) for mask,value in sorted(state.items())))
        formal,phase=to_cuda(state,18)
        assert all(mask.bit_count()==14 for mask in formal)
        payload=P06/f'actual-image-curvature-fourform-grade10-q4-theta18-20010-copy{copy}-longitudinal.bin'
        payload.write_bytes(b'P06PSGH1'+struct.pack('<I',len(formal))+
                            b''.join(struct.pack('<Iq',mask,value) for mask,value in sorted(formal.items())))
        entries.append({'copy':copy,'archive_sha256':sha(archive),
                        'highest_support':len(seed),'D5_support':len(state),
                        'D5_divisor':divisor,'formal_degree':14,'cyclic_phase':phase,
                        'positive_D5':str(positive.relative_to(ROOT)),
                        'positive_D5_sha256':sha(positive),
                        'payload':str(payload.relative_to(ROOT)),
                        'payload_sha256':sha(payload)})
        print('copy',copy,len(seed),len(state),divisor,flush=True)
    # Independent archived highest vectors with a nonzero lowering operator
    # must remain independent, but also save a concrete four-row minor.
    selected=[];pivots=[];reduced=[]
    for mask in sorted(set().union(*(set(s) for s in states))):
        row=[Fraction(s.get(mask,0)) for s in states]
        trial=row[:]
        for pivot,prior in zip(pivots,reduced):
            if trial[pivot]:
                factor=trial[pivot];trial=[a-factor*b for a,b in zip(trial,prior)]
        pivot=next((i for i,v in enumerate(trial) if v),None)
        if pivot is None:continue
        factor=trial[pivot];trial=[v/factor for v in trial]
        selected.append((mask,[int(x) for x in row]));pivots.append(pivot);reduced.append(trial)
        if len(selected)==4:break
    assert len(selected)==4
    matrix=[r for _,r in selected]
    def det4(a):
        a=[[Fraction(x) for x in r] for r in a];d=Fraction(1)
        for i in range(4):
            p=next((j for j in range(i,4) if a[j][i]),None)
            assert p is not None
            if p!=i:a[i],a[p]=a[p],a[i];d=-d
            z=a[i][i];d*=z
            for j in range(i+1,4):
                f=a[j][i]/z;a[j]=[x-f*y for x,y in zip(a[j],a[i])]
        assert d.denominator==1
        return d.numerator
    determinant=det4(matrix);assert determinant
    report={'schema':'p06-grade10-q4-theta18-20010-four-copy-v1','passed':True,
            'source_domain':'H3(V) tensor Lambda3(V), then U composed with i_p',
            'field_pairing':'21','D5_path_count':29,
            'weight_space_columns':len(basis),'entries':entries,
            'independence_witness':{'masks':[m for m,_ in selected],
                                    'rows':matrix,'determinant':determinant},
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (PATHS,FIELD)},
            'scope':'Four exact primitive q4 theta18 20010 D5 and cyclic longitudinal lines. Common null jets, C_sigma, Fhat and selector remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),determinant,flush=True)


if __name__=='__main__':main()
