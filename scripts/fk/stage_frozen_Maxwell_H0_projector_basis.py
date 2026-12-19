#!/usr/bin/env python3
"""Generate and select exact B5 projected seeds for the cubic H0 kernel."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess

import numpy as np

def sh(p):
    return sha256(p.read_bytes()).hexdigest()


def stage(fixture,raw,out,first=0,count=40):
    from stage_frozen_Maxwell_B5_endpoint import (
        FICK,POS,RHO,SIM,coroot,fmod,max_power,root_matrices,write_rational_plan,
    )
    out.mkdir(parents=True,exist_ok=True)
    assert sh(fixture)==FICK
    meta=json.loads((raw/'stage.json').read_text())['cases']['H0']
    op=raw/meta['compact_file']
    assert sh(op)==meta['compact_file_sha256']
    A=np.load(op)['coordinate_basis']
    wt=(4,2,2,2,0);grade=25
    assert len(A)==meta['shape'][1]==356726 and meta['expected_nullity']==28
    frame,roots=root_matrices(json.loads(fixture.read_text()))
    sw,vw,hw,*_=frame
    P=257
    groups=[]
    for k in range(first,first+count):
        rng=np.random.default_rng(508713+k)
        U=rng.choice(len(A),size=512,replace=False)
        data={}
        for idx,x in zip(U,rng.integers(1,P,size=len(U)),strict=True):
            m,h,s=map(int,A[idx])
            assert not s and m.bit_count()==grade
            assert tuple(hw[h][j]+sum(sw[u][j] for u in range(32) if m>>u&1) for j in range(5))==wt
            data[m,h]=int(x-(P if x>P//2 else 0))
        q=next(iter(data))
        mod=out/f'H0-{k:03d}-mod.plan'
        rat=out/f'H0-{k:03d}-rational.plan'
        with mod.open('w') as f:
            def put(*v):print(*v,file=f)
            put('FK_AST_B5_2',P,len(POS),grade)
            for alpha,((e,_,h),(g,_,j)) in reversed(list(zip(POS,roots,strict=True))):
                cap=max_power(wt,alpha,min(grade,32-grade)+3)
                shift=coroot(wt,alpha)+coroot(RHO,alpha)
                assert shift+cap<P
                put(cap,shift,int(alpha in SIM))
                for X in (e,h,g,j):
                    terms=[(i,v,fmod(c,P)) for i,col in enumerate(X) for v,c in col.items()]
                    assert all(z for _,_,z in terms)
                    put(len(terms))
                    for a in terms:put(*a)
            put(len(data))
            for (m,h),x in sorted(data.items()):put(m,h,x%P)
            put(1);put(*q,1)
        write_rational_plan(rat,grade,wt,roots,data,[(q,1)])
        groups.append(dict(index=k,modular_plan=mod.name,modular_sha256=sh(mod),
                           exact_plan=rat.name,exact_sha256=sh(rat)))
    p=out/'H0-projector-plans.json'
    p.write_text(json.dumps(dict(schema='11d-frozen-cubic-H0-B5-projector-frame-v1',
         prime=P,expected_dimension=28,raw_stage_sha256=sh(raw/'stage.json'),
         fixture_sha256=FICK,raw_operands_sha256=sh(op),plans=groups),indent=2,sort_keys=True)+'\n')
    print('staged',len(groups),'exact projector trials',flush=True)


def run_device(directory,exe):
    j=json.loads((directory/'H0-projector-plans.json').read_text())
    P=j['prime']
    cap=128
    count=j['expected_dimension']
    rows={};kept=[];checks=[]
    for b in j['plans']:
        path=directory/b['modular_plan']
        assert sh(path)==b['modular_sha256']
        i=b['index']
        q=directory/f'H0-{i:03d}.projected.bin'
        raw=subprocess.check_output([str(exe),str(path),'21',str(q)])
        direct=json.loads(raw)
        assert direct['simple_raises_zero']==5
        a=np.fromfile(q,dtype=[('key','<u8'),('value','<u4')])
        key=a['key'].copy()
        assert len(a)==direct['final_support'] and np.all(key[1:]>key[:-1])
        # Fixed F_257 linear fingerprint. Rank here never exceeds rank of
        # the full projected columns, so reaching 28 is a certificate.
        key=(key^(key>>30))*np.uint64(0xbf58476d1ce4e5b9)
        key=(key^(key>>27))*np.uint64(0x94d049bb133111eb)
        key^=key>>31
        g=np.zeros(cap,dtype=np.int64)
        np.add.at(g,(key%cap).astype(np.intp),
                  (1+(key>>32)%(P-1)).astype(np.int64)*a['value'].astype(np.int64))
        g%=P
        v=g.copy()
        for k,r in sorted(rows.items()):
            v=(v-v[k]*r)%P
        z=np.flatnonzero(v)
        keep=len(z)>0
        if keep:
            k=int(z[0]); rows[k]=v*pow(int(v[k]),-1,P)%P
            kept.append(dict(b,piv=k,vector_sha256=sh(q),fingerprint=g.tolist()))
        checks.append(dict(index=i,kept=keep,device=direct))
        print('seed',i,'rank',len(rows),'support',len(a),flush=True)
        if len(rows)==count:
            break
    v=dict(schema='11d-frozen-cubic-H0-B5-GPU-modular-projector-rank-v1',
           source=sh(directory/'H0-projector-plans.json'),weighting='128 fixed linear hashes',
           prime=P,rank_lower_bound=len(rows),expected_dimension=count,selected=kept,replays=checks)
    (directory/'H0-projector-selected.json').write_text(json.dumps(v,indent=2,sort_keys=True)+'\n')
    assert len(rows)==count,'projector trials did not reach the expected rank'


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    q=p.add_subparsers(dest='command',required=True)
    S=q.add_parser('stage')
    for k in ('fixture','raw','out'):
        S.add_argument(k,type=Path)
    S.add_argument('--first',type=int,default=0)
    S.add_argument('--count',type=int,default=40)
    T=q.add_parser('device')
    T.add_argument('directory',type=Path)
    T.add_argument('exe',type=Path)
    a=p.parse_args()
    if a.command=='stage':
        stage(a.fixture,a.raw,a.out,a.first,a.count)
    else:
        run_device(a.directory.resolve(),a.exe.resolve())
