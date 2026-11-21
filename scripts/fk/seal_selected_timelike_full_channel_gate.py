#!/usr/bin/env python3
"""Authenticate the sharp closed four-form release gates and literal witnesses."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from stage_selected_timelike_full_channel_gate import WEIGHTS,ROOT_WEIGHT,SMALL


def load(p):
    return json.loads(p.read_text())


def sha(p):
    return sha256(p.read_bytes()).hexdigest()


def bind(root,prime,witness_sha):
    a=load(root/'stage.json')
    assert a['prime']==prime and a['fixture_sha256']==witness_sha and a['closed']
    for f,h in a['projector_bank_hashes'].items():
        name=f if f.endswith('.bin') else f'projector-{f}.bin'
        assert sha(root/name)==h
    for i,j in enumerate(a['jobs']):
        assert tuple(j['weight'])==(*WEIGHTS,SMALL,ROOT_WEIGHT)[i]
        assert sha(root/j['source'])==j['source_sha256']
    return a


def check(root,stage,p,name,index,rank):
    f=root/(name+'.json')
    d=load(f)
    j=stage['jobs'][index]
    assert (d['rows'],d['columns'],d['prime'],d['rank'])==(j['sketch_rows'],j['columns'],p,rank)
    return dict(ranks=d,device_result_sha256=sha(f))


def seal(root,proof,out):
    small=load(root/'timelike-high-positive.json')
    assert small['absolute_bianchi_closed'] and small['exact_projected_small_relation_rows_zero']
    assert (small['source_form_mask'],small['source_fock_mask'],small['complete_charge_actions'])==(43,831,32)
    s=root/'timelike-S4-singlet-attempt'
    sig=load(s/'exact-singlets.json')
    assert sig['witness_payload_sha256']==sha(s/'exact-singlets.npz')
    Z=np.load(s/'exact-singlets.npz')
    for j in (2,14):
        a=sig['looks'][str(j)]
        assert a['source_terms']==240
        assert a['residual_rows']=={'0':1200,'1':1200,'3':13440,'4':0}
        assert all(int(x).bit_count()==j for x in Z[f'columns_{j}'][:,1])
    fields={}
    for p in (257,509):
        u=root/('timelike-full-257' if p==257 else 'timelike-joint-509')
        a=bind(u,p,small['fixture_sha256'])
        L={}
        for k in (3,4):
            L[str(k)]=[check(u,a,p,f'result-{k}-{i}',i,n-(2 if k==4 and i==0 else 0))
                for i,n in enumerate((11680,8872,8250,8250))]
        v=root/f'timelike-joint-{p}'
        b=bind(v,p,small['fixture_sha256'])
        L['S4_root']=check(v,b,p,'result-4-root',5,6664)
        L['S4_with_small']=[check(v,b,p,f'result-{k}-zero',0,11680) for k in ('4-0','4-1','4-0-1')]
        fields[str(p)]=L
    out.write_text(json.dumps(dict(
        schema='11d-selected-closed-fourform-sharp-first-charge-release-v1',
        proof_sha256=sha(proof),single_monomial_witness_sha256=sha(root/'timelike-high-positive.json'),
        exact_singlets_manifest_sha256=sha(s/'exact-singlets.json'),
        exact_channel_release_minimal_sets=[[0,1,3],[3,4]],
        smallest_channel_dimension_released=3872,exact_S4_only_kernel_dim_minimal_clifford=2,
        split_prime_replays=fields,
        scope='First-order closed four-form response with the retained homogeneous channels. No proof of full off-shell supersymmetry or independent remaining ordinary gauges.'),
        indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('root','proof','out'):a.add_argument(k,type=Path)
    seal(**vars(a.parse_args()))
