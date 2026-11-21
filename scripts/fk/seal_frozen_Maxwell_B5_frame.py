#!/usr/bin/env python3
"""Rank the device fingerprints and certify the selected characteristic-zero frame."""
import argparse
from hashlib import sha256
import json
from math import gcd
from pathlib import Path

import numpy as np

from stage_frozen_Maxwell_B5_frame import sha, P


def fp(keys, values):
    keys=np.asarray(keys,dtype=np.uint64)
    z=(keys^(keys>>30))*np.uint64(0xbf58476d1ce4e5b9)
    z=(z^(z>>27))*np.uint64(0x94d049bb133111eb)
    z^=z>>31
    v=np.zeros(256,dtype=np.int64)
    np.add.at(v,(z%256).astype(np.intp),(1+(z>>32)%(P-1)).astype(np.int64)*values)
    return v%P


def pivot(rows, f):
    g=np.asarray(f,dtype=np.int64)
    assert g.shape==(256,) and np.all((0<=g)&(g<P))
    for i,x in sorted(rows.items()):
        g=(g-g[i]*x)%P
    h=np.flatnonzero(g)
    if not len(h):
        return None
    i=int(h[0])
    rows[i]=(g*pow(int(g[i]),-1,P))%P
    return i


def read_jsonl(p):
    return list(map(json.loads,p.read_text().splitlines()))


def dump(p,v):
    q=p.with_suffix(p.suffix+'.partial')
    q.write_text(json.dumps(v,sort_keys=True,indent=2)+'\n')
    q.replace(p)


def select(d):
    f=d/'plans.json'
    a=json.loads(f.read_text())
    src=d/'device.jsonl'
    w=read_jsonl(src)
    assert len(w)==len(a['plans']) and a['prime']==P
    chosen=[]
    rows={}
    for plan, run in zip(a['plans'],w,strict=True):
        assert sha(d/plan['modular'])==plan['modular_sha256']
        assert run['simple_raises_zero']==5 and run['prime']==P
        j=pivot(rows,run['linear_fingerprint'])
        if j is not None:
            chosen.append(dict(plan,pivot=j,device=run))
        if len(rows)==a['expected']:
            break
    assert len(rows)==a['expected'], (d,a['expected'],len(rows))
    out=dict(schema='11d-frozen-Maxwell-B5-frame-device-rank-v1',weight=a['weight'],
             grade=a['grade'],rank=len(rows),plans_sha256=sha(f),device_sha256=sha(src),
             device_wall_seconds=float((d/'device.wall').read_text()),selected=chosen)
    dump(d/'device-selection.json',out)
    print(d.name,'verified device rank',len(rows),'of',a['expected'],
          'in',out['device_wall_seconds'],'seconds',flush=True)


def exact(d):
    orig=d/'plans.json'
    sel=d/'device-selection.json'
    a=json.loads(orig.read_text())
    s=json.loads(sel.read_text())
    assert sha(orig)==s['plans_sha256'] and sha(d/'device.jsonl')==s['device_sha256']
    rows={}
    checks=[]
    for x in s['selected']:
        assert sha(d/x['rational'])==x['rational_sha256']
        prefix=x['rational'].removesuffix('.plan')
        m=json.loads((d/(prefix+'.json')).read_text())
        t=d/(prefix+'.tsv')
        with t.open() as f:
            den=int(f.readline())
            assert m['simple_raises_exact_zero']==5 and den==int(m['shared_denominator'])
            v=m['final_support']
            keys=np.empty(v,dtype=np.uint64)
            vals=np.empty(v,dtype=np.int64)
            acc=sha256()
            acc.update(f'{den}\n'.encode())
            peak=g=0
            probe=(d/x['modular']).read_text().splitlines()[-1].split()
            key_probe=(int(probe[0])<<9)|int(probe[1])
            value_probe=0
            for i,line in enumerate(f):
                acc.update(line.encode())
                k,z=map(int,line.split())
                keys[i]=k
                assert k.bit_count()>0 and (k>>9).bit_count()==a['grade'] and (k&511)<320 and z
                g=gcd(g,z)
                peak=max(peak,abs(z))
                vals[i]=z%P
                if k==key_probe:
                    value_probe=z
            assert i+1==v and np.all(keys[1:]>keys[:-1]) and g
        vals=(vals*pow(den,-1,P))%P
        assert np.count_nonzero(vals)==x['device']['final_support']
        assert value_probe==int(m['probe_numerators'][0])
        assert value_probe*pow(den,-1,P)%P==x['device']['functional_residue']
        f=fp(keys,vals)
        assert np.array_equal(f,x['device']['linear_fingerprint'])
        assert pivot(rows,f)==x['pivot']
        checks.append(dict(trial=x['trial'],raw_support=v,primitive_divisor=str(g),
                           largest_primitive_coefficient=str(peak//g),
                           denominator=str(den),vector_sha256=acc.hexdigest(),exact_zero_raises=5))
        print(d.name,x['trial'],'exact rank',len(rows),'support',v,flush=True)
    assert len(rows)==s['rank']==a['expected']
    dump(d/'exact-seal.json',dict(schema='11d-frozen-Maxwell-B5-exact-projector-frame-v1',
         device_selection_sha256=sha(sel),plans_sha256=sha(orig),
         rank=len(rows),weight=a['weight'],grade=a['grade'],checks=checks,
         scope='Exact simple raising vanishes. Verified fingerprint rank plus character ceiling gives a complete highest-weight frame.'))


def parity(direct, gpu):
    info=json.loads(gpu.read_text())
    a=np.fromfile(direct,dtype=[('key','<u8'),('value','<u4')])
    assert len(a)==info['final_support']
    assert np.all(a['key'][1:]>a['key'][:-1])
    assert np.array_equal(fp(a['key'],a['value'].astype(np.int64)),info['linear_fingerprint'])
    print('verified entire exported vector fingerprint',len(a),sha(direct))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    q=p.add_subparsers(dest='cmd',required=True)
    for n in ('select','exact'):
        q.add_parser(n).add_argument('directory',type=Path)
    r=q.add_parser('parity')
    r.add_argument('direct',type=Path)
    r.add_argument('gpu',type=Path)
    a=p.parse_args()
    if a.cmd=='parity':
        parity(a.direct,a.gpu)
    else:
        {'select':select,'exact':exact}[a.cmd](a.directory)
