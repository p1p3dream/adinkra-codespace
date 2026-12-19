#!/usr/bin/env python3
"""Open only rows 84..87 after the literal natural 84-row carry."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel81_weyl_crosses import (
    A,B,N,P,Q,J,Dual,WeylFrame,weyl,restore,H,inputs,ERRORS,measure)
from p05_full32_metric_d9_panel83_grouped_cache import sha
from p05_full32_metric_d9_panel84_weyl_carry import read_literals, FULL,D1,OLD
from p05_full32_metric_d9_disjoint_panels import Panel
from p05_full32_metric_b8_two_form_pilot import bivector_weyl
from p05_full32_metric_d9_panel81_weyl_crosses import projection_form


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('carry',type=Path)
    ap.add_argument('out',type=Path)
    ap.add_argument('--resume-from',type=Path)
    x=ap.parse_args()
    assert not x.out.exists()
    st=monotonic()
    p=A.load(x.carry)
    assert p['full_native_carry_materialized'] and p['wave_substitution_exact_mod_prime']
    assert p['natural_unit84']==52470 and p['pinned_rows']==list(range(84))
    words,y=inputs()
    assert p['verified_product']==y[:84].tolist()
    tops=list(map(tuple,p['top_ids']))
    piv=list(map(tuple,p['kernel_ids']))
    K=np.array(p['corrected_kernel'],dtype=np.int64)
    T=np.array(p['tau'],dtype=np.int64)
    assert K.shape==T.shape==(42,42) and 8949*J.determinant(K,P)%P==52470
    raw={tuple(k):{j:v for j,v in enumerate(ee,42) if v is not None} for k,ee in p['raw_cache']}
    rows=list(range(84,88))
    wl=[words[i] for i in rows]
    out=dict(schema='p05-d9-panel84-87-sequential-bootstrap-v1',carry=sha(x.carry),old_unit=52470,
             target_rows=rows,prime=P,cap=Q.CAP,literal_reads=[],weyl_reads={},
             literal_84_substitution_verified=True,candidates=[])
    stalled=('two_form','31100',0,2,'full')
    if x.resume_from:
        old=A.load(x.resume_from)
        assert old['carry']==out['carry'] and old['target_rows']==rows
        stage=old['blocker']['stage']
        assert stage[0]=='previous selected column on only new rows'
        stalled=tuple(stage[1])
        assert len(stalled)==5 and stalled[0]=='two_form' and stalled[4]=='full'
        for k,v in old['rows84_87_cache']:
            d=raw.setdefault(tuple(k),{})
            assert all(i not in d for i in rows)
            d.update((i,x) for i,x in zip(rows,v,strict=True) if x is not None)
        out.update(resumed_from=sha(x.resume_from),prior_blocker=old['blocker'],
                   imported_cells=sum(x is not None for _,v in old['rows84_87_cache'] for x in v),
                   previous_compact_stage_not_repeated=True,prior_weyl_cross_cache=True)
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                   rows84_87_cache=[(k,[v.get(i) for i in rows]) for k,v in raw.items() if any(i in v for i in rows)])
        tmp=x.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n');tmp.replace(x.out)
    def cp(t):
        out['literal_reads'].append(t)
        save()
    def put(k,ee):
        raw.setdefault(k,{}).update(zip(rows,ee,strict=True))
        save()
    save()
    s='new direct Weyl carries'
    try:
        if x.resume_from:
            out['new_two_form_dual_groups']=[]
            rd=Dual(wl,np.eye(4,dtype=np.int64),lambda _:None,check_left=False).reader
            pp=None
            def two_form_group(k):
                nonlocal pp,s
                s=('fresh literal transpose recovery',k)
                typ,lab,i,j,mode=k
                assert typ=='two_form' and mode=='full'
                cells=[kk for kk in piv if kk[:3]==k[:3] and len(kk)==5 and kk[4]=='full'
                       and not all(r in raw.get(kk,{}) for r in rows)]
                f,l0,v0,n=rd.high(typ,lab)
                if pp is None:pp=Q.packets(f,True,wl)+Q.packets(f,False,wl)
                nu=n['copy_normalization']['unit_norms']
                for kk in cells:
                    j=kk[3]
                    assert projection_form(f,v0[j],bivector_weyl(f,v0[j]))==nu[j]
                rr=[]
                out['new_two_form_dual_groups'].append(dict(frame=k[:3],ids=cells,
                              norms=[nu[kk[3]] for kk in cells],native_binding=n,rows=rr))
                for j,i0 in enumerate(rows):
                    use=[kk for kk in cells if i0 not in raw.get(kk,{})]
                    if not use:continue
                    a=dict(row=i0,ids=use)
                    rr.append(a)
                    qq=[(0,*q) for k0,*q in pp if k0==j]
                    measure(f,qq,[1],tuple(map(int,lab)),l0[i],[v0[kk[3]] for kk in use],
                            [nu[kk[3]] for kk in use],use,a,save,
                            x.out.with_name(x.out.stem+f'-{lab}-left{i}-row{i0}-dots.json'),
                            weyl_form=bivector_weyl)
                    if 'values' not in a:raise RuntimeError((i0,a.get('blocker')))
                    for kk,v in zip(use,a['values'],strict=True):
                        raw.setdefault(kk,{})[i0]=v
                    save()
            two_form_group(stalled)
        else:
            f=WeylFrame()
            vr,nu,r=restore(f)
            rd=Dual(wl,np.eye(4,dtype=np.int64),lambda _:None,check_left=False).reader
            f1,lo,_,n=rd.high('symmetric_traceless','41000')
            assert f1.F.up==f.F.up and n['E']==r['reused_left_highest']
            l=lo[0]
            pp=N.E.packets(f,wl)
            ff,lo0,v0,nn=rd.high(*OLD[:2])
            q=out['weyl_reads']['old_direct']={}
            z,=read_literals(ff,(4,0,0,0,0),lo0[0],v0,[4125],pp,rows,q,save)
            put(OLD,z)
            q=out['weyl_reads']['new_direct']={}
            z,=read_literals(f,H,l,[vr[1]],[nu[1]],pp,rows,q,save)
            put(D1,z)
            s='new full-quadric Weyl carries'
            pp=Q.packets(f,True,wl)+Q.packets(f,False,wl)
            ps=out['weyl_reads']['full_quadric']=[]
            zz=[[],[]]
            for j,i in enumerate(rows):
                a={}
                ps.append(dict(row=i,axis=a))
                sub=[(0,*k) for t,*k in pp if j==t]
                measure(f,sub,[1],H,l,vr,nu,FULL,a,save,x.out.with_name(x.out.stem+f'-weyl-row{i}-dots.json'))
                if 'values' not in a:raise RuntimeError((i,a.get('blocker')))
                for k,v in enumerate(a['values']):zz[k].append(v)
            for k,v in zip(FULL,zz,strict=True):put(k,v)
        panel=Panel(words,84,88,raw,cp)
        for k in piv+tops:
            if not all(j in raw.get(k,{}) for j in rows):
                if x.resume_from and len(k)==5 and k[0]=='two_form' and k[4]=='full':
                    two_form_group(k)
                else:
                    s=('previous selected column on only new rows',k)
                    panel.read_indices(k,rows)
        R=np.array([[raw[k][j] for j in rows] for k in tops],dtype=np.int64).T
        B0=np.array([[raw[k][j] for j in rows] for k in piv],dtype=np.int64).T
        C=(B0-R@T)%P
        L=C@Q.T.inverse(K)%P
        xx=R@np.array(p['btop'])+B0@np.array(p['kernel_coefficients'])
        rho=(y[84:88]-xx)%P
        out.update(old_witness_values=(xx%P).tolist(),new_target_values=y[84:88].tolist(),
                   projected_target=rho.tolist(),old_kernel_cross=C.tolist(),prefix_eliminator=L.tolist(),
                   old_all_84_columns_on_new_rows_verified=True)
        save()
        # One inexpensive capped candidate, only after all true old crosses.
        s='bounded symmetric-traceless 22000 candidate'
        k=('symmetric_traceless','22000',0,0,'full')
        assert k not in piv
        ee=panel.read_indices(k,list(range(42,88)))
        v=(ee[42:]-L@ee[:42])%P
        out['candidates'].append(dict(id=k,projected=v.tolist(),new_ranks=[Q.B.minor(v[:,None])['rank'],
                        Q.B.minor(np.column_stack((v,rho)))['rank']]))
    except ERRORS as e:
        out['blocker']=dict(stage=s,detail=repr(e))
    save()


if __name__=='__main__':
    main()
