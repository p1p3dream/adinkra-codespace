#!/usr/bin/env python3
"""Probe the three isolated grade-17 to grade-13 first-normal tiles."""

import argparse
from ctypes import CDLL
import json
from pathlib import Path

import numpy as np

from check_frozen_g27_Cartan_actual_canary import eigenspaces
from check_frozen_g27_cartan_rank_dimensions import actual_fock
from check_frozen_grade15_first_normal_tile import matrix, matter_variation, quotient_variation, rank
from check_frozen_null_socle_source_preimage import PLAN_SHA, templates
from frozen_spin9_extremal import POS, SIM
from seal_frozen_grade15_first_normal_tile import det_mod
from seal_frozen_null_right_charge_bridges import rref
from stage_frozen_g27_cartan_augment import H1_coords
from stage_frozen_literal_highest import LiteralPackets, SourceSampler, literal_rows, low_source_coordinates
from verify_descendant_prolongation_certificate import sha


def read(f):
    return json.loads(f.read_bytes())


def stage(root,cap,native,out,prime):
    p=prime
    I=next(i for i in range(1,p) if i*i%p==p-1)
    f=root/'physical-fk-pure-primitive-source-20261119'
    paths=dict(clifford=f/'null-clifford-section-complete-fixture.json',
               metric=f/'null-metric-clifford-fixture.json',plan=f/'strict-A3-formal-plan.bin',caps=cap)
    cl,m,j=map(read,(paths['clifford'],paths['metric'],cap))
    wire=paths['plan'].read_bytes()
    assert sha(paths['plan'])==PLAN_SHA
    types={}
    for row in j['tested_types']:
        if not row['unit_rank_exact'] or row['positive_tile_rank_upper_bound']!=1:
            continue
        if [(q['source_grade'],q['order']) for q in row['higher_source_options']]!=[(17,1)]:
            continue
        types[tuple(row['doubled_highest_weight'])]=row
    assert set(types)=={(8,8,6,2),(9,7,7,1),(10,6,6,0)}
    F=actual_fock(cl)
    H,R=(eigenspaces(cl,a,p,I) for a in (0,16))
    fields=(R,low_source_coordinates(cl,p,I),H1_coords(cl,H,p,I),H)
    Q={g:LiteralPackets(cl,p,I,(25-g)//2) for g in (13,17)}
    axes=m['h_component_labels']
    compiled={}
    lib=CDLL(str(native))
    out.mkdir(parents=True,exist_ok=True)
    results=[]
    for w,t in sorted(types.items()):
        raw={};N=[];widths={}
        audit={}
        for g,q in Q.items():
            geo=sorted({(k,x) for k,V,_ in q.packets for d in V.d for x in d})
            _,audit[g]=q.projection(w,geo,True)
        m13,m17=(len(Q[g].coords(w)) for g in (13,17))
        for g,rows in ((13,m13),(17,m17)):
            shift=(25-g)//2
            blocks=[];widths[g]=[]
            for d,b,X in zip(range(2+shift,6+shift),(-3,-1,1,3),fields,strict=True):
                s=SourceSampler(F,X,R,p,d)
                n=s.count(w)
                widths[g].append(n)
                if not n:continue
                if b not in compiled:
                    _,h,_,a=templates(cl,m,wire,b,active_only=False)
                    a1=matter_variation(cl,wire,b)
                    compiled[b]=a,h,quotient_variation(a1,h,axes,p)
                a,h,N1=compiled[b]
                S=s.sample(w,list(range(n)),n)
                C=literal_rows(a,h,axes,p,d,shift)
                blocks.append(matrix(S,C,None,audit[g],rows,p,I,lib=lib))
                if g==17:N.append(matrix(S,C,N1,audit[13],m13,p,I,normal=True,lib=lib))
            raw[g]=np.concatenate(blocks,axis=1) if blocks else np.zeros((rows,0),dtype=np.int64)
        rawN=np.concatenate(N,axis=1)
        A=Q[17].project(w,raw[17])
        B=Q[13].project(w,raw[13])
        D=Q[13].project(w,rawN)
        for M,g in ((A,17),(B,13),(D,13)):
            for k in SIM:
                _,v=Q[g].take_step(w,M,POS.index(k),0)
                assert not v.any()
        a,b=rank(A,p),rank(B,p)
        assert b==t['unit_rank_ceiling']
        Z=np.block([[A,np.zeros((m17,B.shape[1]),dtype=np.int64)],[D,B]])
        cols=rref(Z,p)[1]
        rows=rref(Z[:,cols].T,p)[1]
        k=len(cols)-a-b
        assert k in (0,1)
        minor=Z[np.ix_(rows,cols)]
        det=det_mod(minor,p)
        assert det
        dst=out/('w-'+'_'.join(map(str,w)))
        dst.mkdir(exist_ok=True)
        np.savez_compressed(dst/'blocks.npz',raw13=raw[13],raw17=raw[17],rawN=rawN,
                            P13=B,P17=A,PN=D)
        result=dict(doubled_highest_weight=w,source_widths=widths,target_rows=[m17,m13],
                    rank17=a,rank13=b,joint_rank=len(cols),finite_field_increment=k,
                    minor_rows=rows,minor_columns=cols,minor_determinant=det,minor_entries=minor.tolist(),
                    blocks_sha256=sha(dst/'blocks.npz'),
                    proved_nonzero_when_grade17_unit_rank_is_its_target_multiplicity=bool(k))
        results.append(result)
        print(w,a,b,len(cols),det,flush=True)
        (out/'receipt.json').write_text(json.dumps(dict(schema='11d-frozen-grade13-isolated-normal-probes-v1',
                  prime=p,imaginary_unit=I,input_sha256={k:sha(v) for k,v in paths.items()},
                  native_binary_sha256=sha(native),results=results),indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    q=argparse.ArgumentParser(description=__doc__)
    for k in ('root','cap','native','out'):
        q.add_argument(k,type=Path)
    q.add_argument('--prime',type=int,default=257)
    stage(**vars(q.parse_args()))
