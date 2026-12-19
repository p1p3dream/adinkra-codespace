#!/usr/bin/env python3
"""Bind the nonpivot Weyl 41000 source and attempt the frozen row-82 read."""
from argparse import ArgumentParser
from pathlib import Path
from shutil import copy2
from subprocess import CalledProcessError
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel81_radical import A,B,N,P,Q,J,PRE,CAR81,ERRORS,Dual,compress,inputs,load
from p05_full32_metric_d9_final80_full31100 import (
    Budget,graph,build_masks,fused,literal_check,make_seeds,right_reverse,fold,projection_form)
from p05_full32_metric_b8_curvature_pilot import WeylFrame,inventory,B as B8
from p05_full32_metric_b8_traceless_shapovalov import weyl
from p05_full32_metric_d9_compact_eval_basis import solver

H=(4,1,0,0,0)
IDS=[('weyl','41000',0,j,'full') for j in range(2)]
OLD=('weyl','40000',0,0,'full')


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('crosses',type=Path)
    ap.add_argument('out',type=Path)
    x=ap.parse_args()
    assert not x.out.exists()
    start=monotonic()
    cross=A.load(x.crosses)
    assert cross['old_row82_preserved_without_replay'] and cross['current_axes']==[81,83]
    prev,old,ca,W,rho,raw,piv,G,K,_=load()
    assert all(k not in piv and k not in raw for k in IDS)
    assert OLD in piv and not (W[1]@np.array(raw[OLD],dtype=np.int64)%P)
    words,y=inputs()
    wl=[words[i] for i in range(42,84)]
    out=dict(schema='p05-d9-panel81-weyl41000-v1',parent=PRE,carry=CAR81,crosses=N.W.digest(x.crosses),
             prime=P,old_unit=16507,axis=82,target_residue=int(rho[1]),ids=IDS,capped_solver=True,cap=Q.CAP,
             archived_weyl_literal_control=dict(id=OLD,value=0,physical_replay=False),new_slots=[])
    c=None
    def save():
        out.update(seconds=monotonic()-start,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        if c:out.update(charged=c.used,meter=c.note())
        t=x.out.with_suffix('.tmp');t.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n');t.replace(x.out)
    save()
    stage='literal Weyl frame and known highest slice'
    try:
        ff=WeylFrame()
        info=next(a for a in inventory() if tuple(a['highest_weight'])==H)
        rd=Dual(wl,W,lambda _:None,check_left=False).reader
        tf,lo,hi,n=rd.high('symmetric_traceless','41000')
        assert len(lo)==info['left_multiplicity']==1 and info['right_multiplicity']==2
        assert tf.F.up==ff.F.up and tf.F.down==ff.F.down
        seed=lo[0]
        for m in ff.F.up:
            z={}
            for e,c0 in seed.items():
                for j,b0 in Q.B.B.ext_act(e,m).items():Q.B.push(z,j,c0*b0)
            assert not z
        hc=B8.ew(tuple(2*x for x in H))
        assert all(sum(Q.WW[i] for i in Q.T.subsets(e))==hc for e in seed)
        assert len(ff.basis(hc))==3912
        out.update(invariant_polarization=ff.defining,reused_left_highest=n['E'],literal_left_raises_zero=True,
                   left_support=len(seed),literal_right_input_slice=3912,expected_right_highest=2)
        save()
        stage='capped genuine Weyl highest solve'
        root=x.out.with_name(x.out.stem+'-binding');root.mkdir()
        tool=solver(root)
        copy2(tool,root/'solve')
        dest=root/'41000';dest.mkdir()
        high,r=B8.highest(ff,H,2,True,dest)
        assert r['weight_size']==3912 and r['rank']==3910 and r['minor'] and len(high)==2
        out['right_highest']=r
        save()
        stage='literal raising, trace and Weyl norms'
        # The WeylFrame trace contains gamma trace, Bianchi and Ricci
        # constraints. Check the coefficient equations again on the exact
        # columns that will be used, including after orthogonalization.
        basis,nm=B8.orthogonal_highs(ff,high)
        for v in high+basis:
            assert all(sum(Q.WW[i] for i in t[:4])+ff.geo['vweights'][t[4]]==hc for t in v)
            z={}
            for k,c0 in v.items():
                for l,b0 in ff.trace(k):Q.B.push(z,l,c0*b0)
            assert not z
            for g0 in B8.ROOTS:
                z={}
                for k,c0 in v.items():
                    for l,b0 in ff.act(k,g0).items():Q.B.push(z,l,c0*b0)
                assert not z
        nu=[projection_form(ff,v,weyl(ff,v)) for v in basis]
        assert nu==nm['unit_pivots'] and all(nu)
        out.update(right_trace_and_raises_zero=True,normalization=nm,native_right_norms=nu,
                   binding_inputs=['41000/R-highest.in','41000/R-highest.out'])
        save()
        stage='literal Weyl row-82 packet support'
        pp=fold(Q.packets(ff,True,wl)+Q.packets(ff,False,wl),W[1],0)
        z,src=compress(pp,H,emit=True,nrows=1,work_cap=Q.CAP)
        pk=[(0,w,w,dict(q),dict(e[0]),()) for w,q,e in src]
        plan=Q.FactoredPlan(ff,H,{r[2] for r in pk})
        rg=graph(plan,pk)
        prep=sum(z['arithmetic_work'])
        out.update(preparation=prep,weighted_exterior=z['multiplicity_weighted_entries_after'][0],
                   packet_sha256=z['compressed_packet_digest'],graph_nodes=len(rg[1]),mask_progress={},fused_progress={})
        assert prep==941668
        c=Budget(prep)
        stage='Weyl actual masks'
        save()
        d,m,a=build_masks(ff,plan,pk,rg,c,out['mask_progress'])
        out.update(masks=a,moves_after_masks=c.used)
        rt=rg[2][-1]
        out['root_intersection_counts']=[len(seed.keys()&d[m[j]]) for j in rt]
        assert rt
        save()
        stage='Weyl literal row-82 common left'
        if not any(out['root_intersection_counts']):
            out['empty_root_intersection']=True
            out['new_slots']=[dict(id=k,native_norm=n0,value=0,structural=True) for k,n0 in zip(IDS,nu,strict=True)]
        else:
            t,nodes=fused(ff,plan,pk,seed,rg,d,m,c,out['fused_progress'])
            assert nodes or not t
            out['moves_after_left']=c.used
            if not t:
                out['empty_dot_table']=True
                out['new_slots']=[dict(id=k,native_norm=n0,value=0,structural=True) for k,n0 in zip(IDS,nu,strict=True)]
            else:
                a0=literal_check(ff,plan,pk,seed,rg[0],t,nodes,c)
                assert a0['compared_nonzero']
                path=x.out.with_name(x.out.stem+'-dots.json')
                path.write_text(json.dumps([(*k,v) for k,v in sorted(t.items())],separators=(',',':'))+'\n')
                out.update(literal_control=a0,literal_dot_table=N.W.digest(path))
                stage='native Weyl right transpose'
                B.S.weyl=weyl
                u,a1=make_seeds(ff,plan,rg[0],t,pk,Q.CAP-c.used)
                c.meter('right_seed_assembly',a1['moves'])
                q,p0=right_reverse(ff,plan,u,c)
                out.update(right_seeds=a1,right_transpose=p0)
                for v,k,norm in zip(basis,IDS,nu,strict=True):
                    c.meter('right_native_pairing',len(v))
                    s=sum(x*q.get(k,0) for k,x in v.items())*pow(norm,-1,P)%P
                    out['new_slots'].append(dict(id=k,native_norm=norm,value=s,structural=False))
        if any(t['value'] for t in out['new_slots']):
            z=next(t for t in out['new_slots'] if t['value'])
            out['natural_singleton_gain']=dict(id=z['id'],row=82,value=z['value'],unit=16507*z['value']%P,
                  modular_coefficient=int(rho[1])*pow(z['value'],-1,P)%P)
    except (*ERRORS,CalledProcessError) as e:
        out['blocker']=dict(stage=stage,detail=repr(e))
    save()


if __name__=='__main__':
    main()
