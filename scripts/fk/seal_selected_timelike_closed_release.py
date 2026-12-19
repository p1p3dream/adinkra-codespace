#!/usr/bin/env python3
"""Seal the Bianchi-closed one-monomial witness and the exact rank gates."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import struct

import numpy as np

from stage_selected_timelike_channel_release import literal,projected,wt_slots
from stage_selected_timelike_full_channel_gate import SMALL


def sha(f):
    return sha256(f.read_bytes()).hexdigest()


def mix(x):
    mask=(1<<64)-1
    x=((x^(x>>30))*0xbf58476d1ce4e5b9)&mask
    x=((x^(x>>27))*0x94d049bb133111eb)&mask
    return x^(x>>31)


def small(fixture,direct,gpu,out):
    sw,vw,gu,gw,B=literal(fixture)
    created,ft,_,_,_,_=wt_slots(sw,vw,1,True)
    source=json.loads((direct/'stage.json').read_text())
    assert source['fixture_sha256']==sha(fixture) and source['closed'] and source['chirality']==1
    row=next(x for x in source['jobs'] if tuple(x['weight'])==SMALL)
    assert row['columns']==1
    f=direct/row['operand'];assert row['operand_sha256']==sha(f)
    z=np.load(f)
    m,fo=int(z['source_keys'][0,0]),int(z['source_keys'][0,1])
    assert m&1 and m.bit_count()==4
    nz={r:int(np.count_nonzero(z['A'][z['projected_keys'][:,0]==r])) for r in (0,1,3,4)}
    assert nz[0]==nz[1]==0 and nz[3] and nz[4]
    ops=json.loads((gpu/'stage.json').read_text());assert ops['fixture_sha256']==sha(fixture)
    job=gpu/ops['jobs'][4]['source']
    w=job.read_bytes()
    _,p,n,rows,seed=struct.unpack('<8sIIIQ',w[:28])
    assert (p,n,rows)==(257,1,16)
    assert sha(job)==ops['jobs'][4]['source_sha256']
    assert struct.unpack('<HH',w[-4:])==(m,fo)
    actions=np.frombuffer(w,dtype='<i4',offset=28,count=96).reshape(32,3)
    projections=projected(sw,vw,gu,gw,(0,1,3,4))
    live=0
    for a,(j,create,c) in enumerate(actions):
        if bool(fo>>int(j)&1)==bool(create):continue
        live+=1
        assert not projections[0,m,a] and not projections[1,m,a]
    assert live==16
    result={}
    for r in (3,4):
        ans=np.zeros(rows,dtype=np.int64)
        for k,x in zip(z['projected_keys'],z['A'][:,0],strict=True):
            r0,fd,slot=map(int,k)
            if r0!=r:continue
            h=mix(((fd<<12)|slot)^seed)
            ans[h%rows]+=int(x)*((h>>32)%(p-1)+1)
        t=gpu/f'check-{r}.u16c'
        assert np.array_equal(ans%p,np.fromfile(t,dtype='<u2'))
        result[str(r)]=dict(nonzero_literal_rows=nz[r],cpu_gpu_sketch_byte_parity=sha(t))
    report=dict(schema='11d-selected-timelike-Bianchi-pure-source-witness-v1',
      fixture_sha256=sha(fixture),weight=list(SMALL),source_form_mask=m,source_fock_mask=fo,
      source_occupied_basis=[int(created[x]) for x in range(16) if fo>>x&1],
      absolute_bianchi_closed=True,exact_projected_small_relation_rows_zero=True,
      complete_charge_actions=32,nonzero_fock_charge_actions=live,
      nonzero_projection_by_retained_large_channel=result)
    out.write_text(json.dumps(report,sort_keys=True,indent=2)+'\n')
    print(report,flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('fixture','direct','gpu','out'):a.add_argument(k,type=Path)
    small(**vars(a.parse_args()))
