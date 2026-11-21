#!/usr/bin/env python3
"""Turn a literal PBW28 sample rank gap into a cutoff exclusion if warranted."""

import argparse
import json
import os
from pathlib import Path
import subprocess

import numpy as np

from run_frozen_flat_top_leading import load, put, sh
from seal_frozen_flat29_degree3 import determinant


def pivots(rank,path,rows,cols):
    data=subprocess.check_output([str(rank.resolve()),str(rows),str(cols),str(path),'1'],
                                 env={**os.environ,'FK_RANK_PIVOTS':'1'}).decode().splitlines()
    assert len(data)==2
    r,k=map(json.loads,data)
    assert r['prime']==257 and r['rows']==rows and r['columns']==cols
    assert r['rank']==len(k) and len(set(k))==len(k)
    return k


def run(earlier,signed,root,inventory,gauges,sample,calibration,rank):
    a=load(sample/'sample-result.json')
    if (sample/'sealed.json').is_file():
        assert load(sample/'sealed.json')['input_sha256']['sample']==sh(sample/'sample-result.json')
        return
    p=load(sample/'planned-rows.json')
    k=load(gauges)
    d=load(calibration/'sample-result.json')
    assert d['old_staged_byte_parity'] and d['columns']==408
    assert d['ranks']['coeff']['rank']==399 and d['ranks']['augmented']['rank']==400
    assert a['source_momentum_degree']==4 and a['prime']==257 and a['columns']==1254
    assert a['independent_direct_cuda_control']['all_entries_match']
    root=Path(a['source_root_basis_directory'])
    assert root.parent==signed.resolve().parent
    assert a['source_root_result_sha256']==sh(root/'root-result.json')
    assert a['input_sha256']['plan']==sh(sample/'planned-rows.json')
    assert a['input_sha256']['geometry']==sh(sample/'geometry/band-stage.json')
    assert a['input_sha256']['routes']==sh(sample/'geometry/A3-routes.bin')
    assert a['independent_direct_cuda_control']['device_replay_sha256']==sh(sample/'direct-control/band-device.json')
    layout=load(signed/'layout.json')
    R=load(root/'root-result.json')
    assert layout['inventory_sha256']==sh(inventory)
    assert R['signed_layout_sha256']==sh(signed/'layout.json') and R['prime']==a['prime']
    assert p['exact_anchor_sha256']==R['anchor_sha256']
    old=load(earlier/'audited-degree3.json')
    assert old['characteristic_zero_exclusion'] and old['source_dimension']==408
    assert a['source_blocks'][0]['source_sha256']==sh(earlier/'merged-source.npz')
    V,=load(inventory)['packets']
    by_case={q['name']:q for q in a['source_blocks'][1:]}
    counts={}
    for g in V['carriers']:
        u,=[b for b in g['grades'] if b['momentum_degree']==4]
        counts[('H' if g['field']=='frame' else 'scale')+str(u['exterior_degree'])]=(u['open_pair_coordinates'],u['hom_dimension'])
    assert counts=={'H21':(903564,836),'scale22':(746,10)}
    for name,(n,j) in counts.items():
        f=R['root_bases'][name]
        assert by_case[name]['source_sha256']==f['basis_sha256']==sh(root/(name+'.basis.bin'))
        assert f['columns']==n and f['field_rank']==n-j and f['nullity']==j
        assert f['full_signed_root_residual_verified']
    assert k['pbw_degree']==28 and k['highest_weight']==[6,6,6,0,0]
    upper=a['columns']-k['exact_vector_image_dimensions_from_cutoff_one'][3]
    assert upper==1199 and p['original_shape']==[532482,1]
    rows=p['pivot_rows']; assert rows==sorted(set(rows))
    assert rows[0]>=0 and rows[-1]<p['original_shape'][0]
    m=len(rows);n=a['columns'];q=a['prime']
    assert m==a['literal_sample_rows']
    c,e=(a['ranks'][v]['rank'] for v in ('coeff','augmented'))
    assert c<=upper and c<=e<=c+1
    cf=sample/'coeff.u16c';af=sample/'augmented.u16c'
    assert sh(cf)==a['input_sha256']['coefficients'] and sh(af)==a['input_sha256']['augmented']
    M=np.memmap(af,mode='r',dtype='<u2',shape=(n+1,m))
    N=np.memmap(cf,mode='r',dtype='<u2',shape=(n,m))
    assert np.array_equal(M[:n],N)
    result=dict(schema='frozen-flat-pbw28-degree4-sample-audit-v1',characteristic_zero_exclusion=False,
        coefficient_rank_exact_upper_bound=upper,source_columns=n,checked_literal_rows=m,
        coefficient_rank_in_field=c,augmented_rank_in_field=e,full_layout_claim=False,
        input_sha256=dict(sample=sh(sample/'sample-result.json'),source_inventory=sh(inventory),
            gauge_bound=sh(gauges),degree3=sh(earlier/'audited-degree3.json'),
            quartic_root=sh(root/'root-result.json'),calibration=sh(calibration/'sample-result.json')))
    if c==upper and e==upper+1:
        trans=sample/'augmented-transpose.u16c'
        with trans.open('wb') as f:
            for i in range(0,m,2048):np.ascontiguousarray(M[:,i:i+2048].T).tofile(f)
        cc=pivots(rank,af,m,n+1)
        rr=pivots(rank,trans,n+1,m)
        assert len(cc)==len(rr)==e and n in cc
        square=M[np.ix_(cc,rr)].T.astype('<u2')
        det=determinant(square,q)
        assert det
        z=sample/'independent-augmented-minor.u16'
        square.tofile(z)
        result.update(characteristic_zero_exclusion=True,characteristic_zero_rank=c,
            characteristic_zero_augmented_rank=e,minor=dict(prime=q,determinant=det,
                full_row_indices=[rows[k] for k in rr],sample_row_indices=rr,columns=cc,sha256=sh(z)))
    put(sample/'sealed.json',result)
    print(sample/'sealed.json',flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('earlier','signed','root','inventory','gauges','sample','calibration','rank'):
        a.add_argument(k,type=Path)
    run(**vars(a.parse_args()))
