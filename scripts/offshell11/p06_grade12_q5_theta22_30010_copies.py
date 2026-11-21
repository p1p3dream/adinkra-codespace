#!/usr/bin/env python3
"""Two regular q5 theta22 30010 copies from archived H4 Lefschetz seeds."""
from __future__ import annotations

import hashlib
import json
import math
import struct
import sys
from collections import defaultdict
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
OLD=P06/'actual-image-curvature-fourform-grade14-q5-theta24-30010-source.json'
OUT=P06/'actual-image-curvature-fourform-grade12-q5-theta22-30010-copies.json'


def sha(path:Path)->str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main()->None:
    old=json.loads(OLD.read_text())
    assert old['passed'] and old['D5_path_count']==103
    assert old['opposite_invariant_pairing']=='84'
    paths=[tuple(x) for x in old['D5_paths']]
    coeffs=old['integer_path_coefficients']
    source_basis=weight_basis(12,highest('30010'),half_groups(0),half_groups(16))
    target_basis=weight_basis(22,highest('30010'),half_groups(0),half_groups(16))
    assert len(source_basis)==3918 and len(target_basis)==842
    entries=[];states=[]
    for copy in (1,2):
        archive=ARCHIVE/f'level12_30010_highest_weight_kernel_{copy}.i16le'
        raw=archive.read_bytes();assert len(raw)==2*len(source_basis)
        values=struct.unpack('<'+'h'*len(source_basis),raw)
        source={m:v for m,v in zip(source_basis,values) if v}
        seed={m:v for m in target_basis if (v:=coefficient(m,source,5))}
        assert seed and all(not source_step(seed,r,True) for r in range(5))
        divisor=math.gcd(*seed.values());seed={m:v//divisor for m,v in seed.items()}
        state=defaultdict(int)
        for path,c in zip(paths,coeffs):
            if not c:continue
            descendant=seed
            for root in path:descendant=source_step(descendant,root,False)
            for mask,value in descendant.items():state[mask]+=c*value
        state={m:v for m,v in state.items() if v}
        assert state and all(not source_step(state,r,True) for r in range(4))
        assert not fifth(state)
        assert all(weight(m)==(2,2,2,0,0) and m.bit_count()==22 for m in state)
        gcd=math.gcd(*state.values());state={m:v//gcd for m,v in state.items()}
        states.append(state)
        positive=P06/f'actual-image-curvature-fourform-grade12-q5-theta22-30010-copy{copy}-positive-D5.bin'
        positive.write_bytes(b'P06G12L1'+struct.pack('<I',len(state))+
                             b''.join(struct.pack('<Iq',m,v) for m,v in sorted(state.items())))
        payload,phases=to_cuda(state,22)
        path=P06/f'actual-image-curvature-fourform-grade12-q5-theta22-30010-copy{copy}-longitudinal.bin'
        path.write_bytes(b'P06PSGH1'+struct.pack('<I',len(payload))+
                         b''.join(struct.pack('<Iq',m,v) for m,v in sorted(payload.items())))
        entries.append({'copy':copy,'archive_sha256':sha(archive),
                        'theta22_seed_support':len(seed),'seed_divisor':divisor,
                        'D5_support':len(state),'D5_divisor':gcd,
                        'five_D5_raising_checks':True,'cyclic_phase':phases,
                        'formal_degree':10,'positive_D5':str(positive.relative_to(ROOT)),
                        'positive_D5_sha256':sha(positive),
                        'payload':str(path.relative_to(ROOT)),
                        'payload_sha256':sha(path)})
        print('copy',copy,len(state),flush=True)
    assert len(states)==2
    a,b=states
    witness=next((m,a[m]) for m in sorted(a) if m not in b)
    receipt={'schema':'p06-grade12-q5-theta22-30010-two-copy-v1','passed':True,
             'regular_source_domain':'H⁴(V) tensor Lambda³(V)',
             'physical_E3_opposite_pairing':'84','physical_field_reference_sha256':sha(OLD),
             'D5_path_count':len(paths),'source_weight_basis_columns':len(source_basis),
             'target_weight_basis_columns':len(target_basis),
             'independence_witness_positive_D5':list(witness),'entries':entries,
             'scope':'Two independent theta22 30010 regular D5 longitudinal target lines from L^5 of archived theta12 seeds, exact cyclic formal-degree10 payloads and nonzero H4 field pairing. Free Hom scales; no C_sigma, Fhat or selector.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),[len(s) for s in states])


if __name__=='__main__':main()
