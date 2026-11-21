#!/usr/bin/env python3
"""Two exact theta18 30100 highest lines for grade10 q4 source typing."""
from __future__ import annotations

import hashlib
import json
import struct
import sys
import time
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts'))
from generate_level18_direct_kernels import (PRIME,half_groups,raising_rows,
    sparse_echelon,primitive_integer_nullspace)
from p06_psi_gamma_traceless_highest import source_step

P06=ROOT/'docs/11d-offshell-work/P06'
OUT=P06/'actual-image-curvature-fourform-grade10-q4-theta18-30100-highest-preflight.json'


def sha(path:Path)->str:return hashlib.sha256(path.read_bytes()).hexdigest()


def main()->None:
    started=time.time()
    basis,rows=raising_rows('30100',half_groups(0),half_groups(16))
    print('built',len(basis),len(rows),round(time.time()-started,2),flush=True)
    assert len(basis)==12292
    pivots,width=sparse_echelon(rows,len(basis),PRIME)
    print('rank',len(pivots),'max_width',width,round(time.time()-started,2),flush=True)
    assert len(pivots)==12290
    free,vectors=primitive_integer_nullspace(rows,len(basis),pivots,PRIME)
    assert len(free)==len(vectors)==2
    entries=[]
    for copy,vector in enumerate(vectors,1):
        state={mask:value for mask,value in zip(basis,vector) if value}
        assert all(not source_step(state,root,True) for root in range(5))
        max_abs=max(abs(v) for v in state.values())
        width_bytes=2 if max_abs<=32767 else 4
        assert width_bytes==4 or max_abs<=32767
        payload=P06/f'actual-image-curvature-fourform-grade10-q4-theta18-30100-highest-copy{copy}.bin'
        payload.write_bytes(b'P06G10H1'+struct.pack('<II',len(basis),width_bytes)+
                            (struct.pack('<' + ('h' if width_bytes==2 else 'i')*len(vector),*vector)))
        entries.append({'copy':copy,'free_column':free[copy-1],
                        'support':len(state),'max_abs_coefficient':max_abs,
                        'first_cell':list(min(state.items())),
                        'payload':str(payload.relative_to(ROOT)),
                        'payload_sha256':sha(payload)})
        print('copy',copy,len(state),max_abs,flush=True)
    report={'schema':'p06-grade10-q4-theta18-30100-highest-preflight-v1',
            'passed':True,'theta_degree':18,'spin11_type':'30100',
            'weight_space_columns':len(basis),'raising_rows':len(rows),
            'raising_rank_mod_prime':len(pivots),'modulus':PRIME,
            'highest_dimension':2,'max_modular_pivot_width':width,
            'entries':entries,'elapsed_seconds':round(time.time()-started,2),
            'scope':'Two exact B5 highest source lines only. E3 field Clebsch, D5 descendants, cyclic payloads, C_sigma, Fhat and selector remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),round(time.time()-started,2),flush=True)


if __name__=='__main__':main()
