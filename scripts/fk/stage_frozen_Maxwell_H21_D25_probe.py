#!/usr/bin/env python3
"""Stage the first excluded D25 row on the p^5 H21 literal wedge packet."""
import argparse
from collections import defaultdict
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from stage_frozen_Maxwell_top_intertwiners import action_basis


def sh(f):
    return sha256(f.read_bytes()).hexdigest()


def bits(m):
    return [j for j in range(32) if m>>j&1]


def wedge_sign(j,m):
    assert not m>>j&1
    return (-1)**((m&((1<<j)-1)).bit_count())


def run(fixture, weighted, packet, report, out):
    out.mkdir(parents=True,exist_ok=True)
    z=json.loads(report.read_text())
    u=z['degree27_exact_joint_rank']
    sel=z['exact_selected_D25_row_numbers']
    t=[(j-u,a,b) for j,a,b in z['exact_degree25_normalization_row_combination'] if j>=u]
    assert len(t)==1
    pos,real,imag=t[0]
    row=sel[pos]
    assert z['input_sha256']['weights']==sh(weighted)
    assert z['input_sha256']['stage']==sh(packet/'packet.json')
    a=np.load(packet/'weighted-packet.npz')
    q=np.load(weighted)
    mw,readout=map(int,q['D25'][row])
    assert mw.bit_count()==25
    DA=a['D25_by_word']
    valid=a['D25_by_word_valid']
    I=np.argwhere(valid&(DA[...,1]==row))
    assert I.shape==(1,2)
    pos0,pos1=map(int,I[0])
    assert DA[pos0,pos1,0]==readout
    links=[]
    for op,c,phase in a['DA25_inputs'][pos0][a['DA25_inputs_valid'][pos0]]:
        v,fc=map(int,a['A3_rows'][c])
        f,d=divmod(int(op),32)
        if v.bit_count()==26:
            continue
        assert v.bit_count()==24 and (v|1<<d)==mw and v!=mw
        assert f==fc and int(phase)==wedge_sign(d,v)
        links.append((v,f,d))
    sw,vw,hw,*_=action_basis(json.loads(fixture.read_text()))
    weight=(2,2,2,-8,0)
    byweight=defaultdict(list)
    for h,w in enumerate(hw):byweight[w].append(h)
    ids={v:j for j,v in enumerate(combinations(range(32),3))}
    keys={}
    edges=[]
    for v,f,d in links:
        vd=bits(v)
        for D in combinations(vd,3):
            b=sum(1<<i for i in D)
            m=v^b
            wh=tuple(x-sum(sw[k][j] for k in bits(m)) for j,x in enumerate(weight))
            hs=byweight.get(wh,())
            if not hs:continue
            sign=wedge_sign(d,v)
            mr=m
            for j in reversed(D):
                sign*=wedge_sign(j,mr)
                mr|=1<<j
            assert mr==v
            for h in hs:
                k=keys.setdefault((m,h,0),len(keys))
                edges.append((h*4960+ids[D],f,f*32+d,k,sign))
    order=sorted(keys)
    ix={keys[k]:j for j,k in enumerate(order)}
    edge=np.array([(op,f,inp,ix[k],sg) for op,f,inp,k,sg in edges],dtype='<i4')
    assert len(edge)>0 and np.bincount(edge[:,3]).max()*128<2**31
    p=out/'H21-D25-sparse-routes.npz'
    np.savez_compressed(p,keys=np.array(order,dtype='<u4'),edges=edge,output_field=readout)
    (out/'H21-D25-sparse-routes.json').write_text(json.dumps(dict(
        schema='11d-frozen-H21-D25-obstruction-row-v1',
        source_exterior_degree=21,source_momentum_degree=5,Cartan_source_weight=weight,
        obstruction_relation_sha256=sh(report),old_D25_row=row,old_obstruction_row_coefficient=[real,imag],
        output_PBW_mask=mw,output_Cartan_field=readout,distinct_A24_D25_links=len(links),
        source_coordinates=len(keys),literal_wedge_edges=len(edges),
        stages=dict(routed_inputs=sh(p),weights=sh(weighted))),indent=2,sort_keys=True)+'\n')
    print('H21 direct wedge',len(keys),len(edges),len(links),row,mw,readout,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('fixture','weighted','packet','report','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    run(a.fixture,a.weighted,a.packet,a.report,a.out)
