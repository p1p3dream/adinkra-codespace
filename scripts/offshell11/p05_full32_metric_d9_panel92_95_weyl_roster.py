#!/usr/bin/env python3
"""Unread native Weyl rights on a frozen four-row Schur panel."""
from argparse import ArgumentParser
from pathlib import Path
from shutil import copy2
from tarfile import open as taropen
from tempfile import mkdtemp
from subprocess import CalledProcessError
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel81_weyl_crosses import (
    DOC,A,B8,N,P,Q,J,Dual,WeylFrame,measure,fold,compress,graph,inputs,ERRORS,INVENTORY,weyl,projection_form)
from p05_full32_metric_d9_panel83_grouped_cache import d9,sha
from p05_full32_metric_d9_panel88_weyl_materialize import rebind,FOLD
from p05_full32_metric_b8_traceless_weyl import LiteralWeyl
from p05_full32_metric_d9_compact_eval_basis import solver

CROSS='a65beca817336ed43f48b5894e699e3b3aadf8d10e02e759303e70332d2bf780'
CARRY='3d7bfe5874958aed5c4fb5e9ff408fa18fefec8424fb0543b4c6463e4dbc3c8f'
CROSS96='3fb44cbd3db249847d9ee6af049748e7c5f47b8370c9e5afb38b381428f16279'
CARRY96='de2d29ab4218c06b604e7d12f226b2c5703c15741fcbc0e56059c57648dc8a10'
CROSS100='66e64b5411fd043d32ad818b6d1ef18a4846628041f438a1a9c348e848d71ab1'
CARRY100='bf3123c7543c04d6e218e1fa0026d60fa87045e466c207f4c51854cc85790e8e'
BASELINES={
    92:(CROSS,CARRY,30757,[47678,5785,24466,24214]),
    96:(CROSS96,CARRY96,16026,[11357,30347,53269,54612]),
    100:(CROSS100,CARRY100,5055,[32181,21407,27828,35310]),
}


def context(carry,start=92):
    stop=start+4
    n=start-42
    sig,cg,u,ref=BASELINES[start]
    f=d9(f'panel{start}_{stop-1}_bootstrap')
    assert sha(f)==sig and sha(carry)==cg
    b=A.load(f)
    q=A.load(carry)[f'literal_natural{start}_carry']
    assert b['carry']==cg and b[f'all_{start}_old_crosses_verified'] and q['unit']==u
    words,y=inputs()
    assert q['verified_product']==y[:start].tolist()
    rows=b['rows']
    assert rows==list(range(start,stop))
    wr=list(range(42,stop))
    tops=list(map(tuple,q['top_ids']))
    piv=list(map(tuple,q['kernel_ids']))
    raw={tuple(k):v[:] for k,v in q['raw_cache']}
    for k,v in b['new_cache']:
        assert len(raw[tuple(k)])==n
        raw[tuple(k)].extend(v)
    R=np.array([raw[k] for k in tops],dtype=np.int64).T
    E=np.array([raw[k] for k in piv],dtype=np.int64).T
    U=np.array(q['top_matrix'],dtype=np.int64)
    T=np.array(q['tau'],dtype=np.int64)
    K=(E-R@T)%P
    assert np.array_equal(K[:n],q['corrected_kernel'])
    assert J.determinant(K[:n],P)*8949%P==u
    L=K[n:]@Q.T.inverse(K[:n])%P
    assert np.array_equal(L,b['prefix_eliminator'])
    W=np.column_stack((-L,np.eye(4,dtype=np.int64)))%P
    assert not (W@K%P).any()
    C=W@R@Q.T.inverse(U)%P
    assert np.array_equal(C@U%P,W@R%P)
    r=(y[start:stop]-R[n:]@np.array(q['btop'])-E[n:]@np.array(q['kernel_coefficients']))%P
    assert r.tolist()==b['projected_residual']==ref
    return words,y,rows,wr,tops,piv,raw,R,E,U,T,L,W,C,r


def separator(G,rho):
    V=np.asarray([g[1] for g in G],dtype=np.int64).reshape(-1,4).T
    m=Q.B.minor(V)
    a=Q.B.minor(np.column_stack((V,rho)))
    if m['rank']==a['rank']:return None
    I=m['rows'];j=m['cols']
    for i in range(4):
        if i in I:continue
        l=np.eye(4,dtype=np.int64)[i]
        if I:l[I]=(-V[i,j]@Q.T.inverse(V[np.ix_(I,j)]))%P
        if l@rho%P:
            assert not (l@V%P).any()
            return l
    raise AssertionError('nonzero target dual not found')


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('carry',type=Path)
    ap.add_argument('out',type=Path)
    ap.add_argument('--start',type=int,choices=BASELINES,default=92)
    ap.add_argument('--resume-from',type=Path)
    x=ap.parse_args()
    assert not x.out.exists()
    st=monotonic()
    start=x.start
    words,y,rows,wr,tops,piv,raw,R,E,U,T,L,W,C,rho=context(x.carry,start)
    src=d9('panel86_87_weyl_next')
    assert sha(src)==FOLD
    prev=A.load(src)
    known={k:U@T[:,i]%P for i,k in enumerate(piv)}
    cb,cc,uu,_=BASELINES[start]
    out=dict(schema=f'p05-d9-panel{start}-{start+3}-projected-weyl-roster-v1',
        cross=cb,carry=cc,prime=P,cap=Q.CAP,rows=rows,target=rho.tolist(),old_unit=uu,
        groups=[],tested=[],gains=[],preflights=[],new_bindings=[],unchanged_selected_cells=4*start,
        no_old_source_top_or_cross_replay=True)
    if x.resume_from:
        prev0=A.load(x.resume_from)
        assert start==96 and prev0['cross']==CROSS96 and prev0['carry']==CARRY96 and prev0['blocker']
        assert prev0['projected_rank']==2 and prev0['blocker']['stage'][1]=='42111'
        out=prev0
        out['resumed_from']=sha(x.resume_from)
        out['preserved_capped_routes']=[out.pop('blocker')]
        out['prior_separator']=out.pop('separator',None)
        out['binding_origins']={m['highest']:x.resume_from.name for m in out['new_bindings']}
    if start==100:
        a=d9('panel96_99_weyl_roster')
        b=d9('panel96_99_weyl_roster_tail')
        a0,b0=A.load(a),A.load(b)
        assert b0['resumed_from']==sha(a)
        assert A.load(x.carry)['parent']==sha(b)
        registries={m['highest']:(a,a0) for m in a0['new_bindings'] if m['highest']!='42111'}
        registries.update({m['highest']:(b,b0) for m in b0['new_bindings'] if m['highest'] not in {'42111','41111'}})
        registries.update({m['highest']:(src,prev) for m in prev['new_bindings']})
        out.update(binding_origins={},parked={'42111':a0['blocker']},native_frames={})
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        q=x.out.with_suffix('.tmp')
        q.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');q.replace(x.out)
    def reg(k,v,G):
        a=np.asarray(v,dtype=np.int64)
        out['tested'].append(dict(id=k,vector=a.tolist()))
        M=np.array([q[1] for q in G]+[a],dtype=np.int64).T
        rk=Q.B.minor(M)['rank']
        if rk>len(G):
            G.append((k,a))
            aug=Q.B.minor(np.column_stack((M,rho)))['rank']
            l=separator(G,rho)
            out['gains'].append(dict(id=k,vector=a.tolist(),projected_rank=rk,target_augmented_rank=aug,
                         target_in_modular_span=aug==rk,remaining_separator=None if l is None else l.tolist()))
        save()
    save()
    stage='native sibling roster'
    gain=[(tuple(x['id']),np.array(x['vector'],dtype=np.int64)) for x in out['gains']]
    try:
        f=WeylFrame();wl=[words[j] for j in wr]
        rd=Dual(wl,W,lambda _:None,check_left=False).reader
        chart=A.load(DOC/'p05_full32_metric_top_chart-20261203.json')['chart_rows']
        ctl=LiteralWeyl(f)
        pt,_=ctl.packets(chart,range(42));lp=N.E.packets(f,wl)
        banks=[fold(lp,W[i],0)+fold(pt,(-C[i])%P,0) for i in range(4)]
        def arm(lab,h,lo,vr,nu,new,ctl_id=None,*,controls=()):
            nonlocal stage
            ct=list(controls) or ([ctl_id] if ctl_id else [])
            assert not set(new)&set(tops+piv) and set(ct)<=set(piv)
            combo=new+ct
            g=dict(highest=lab,ids=combo,axes=[],native_norms=[nu[k[3]] for k in combo],control=ctl_id)
            if controls:
                g['controls']=ct
            if ct:
                a0=W@np.array([raw[k] for k in ct]).T%P
                assert np.array_equal(C@np.array([known[k] for k in ct]).T%P,a0) and np.any(a0)
                if not controls:a0=a0[:,0]
                g['nonzero_cached_control_parts']=a0.tolist()
            out['groups'].append(g)
            save()
            vv=[]
            for i,p in enumerate(banks):
                stage=('normalized shared adjoint',lab,start+i)
                z,src=compress(p,h,emit=True,nrows=1,work_cap=Q.CAP)
                pk=[(0,w,w,dict(q),dict(e[0]),()) for w,q,e in src]
                pl=Q.FactoredPlan(f,h,{r[2] for r in pk})
                rg=graph(pl,pk)
                a=dict(row=start+i)
                g['axes'].append(a)
                measure(f,p,[1],h,lo[0],[vr[k[3]] for k in combo],[nu[k[3]] for k in combo],combo,a,save,
                        x.out.with_name(x.out.stem+f'-{lab}-row{start+i}-dots.json'),prepared=(z,pk,pl,rg))
                if 'values' not in a:raise RuntimeError((lab,start+i,a.get('blocker')))
                if ct:assert a['values'][len(new):]==[0]*len(ct)
                vv.append(a['values'][:len(new)])
            for k,a in zip(new,np.asarray(vv).T,strict=True):reg(k,a,gain)
        used={'40000','41000','42000','43000','42110'}
        for lab in (('42110','43000') if start==92 else ()):
            h,e,vr,nu=rebind(f,rd,prev,lab)
            ids=[('weyl',lab,0,j) for j in range(len(vr))]
            sel=[k for k in ids if k in piv];un=[k for k in ids if k not in piv]
            assert [k[3] for k in un]==([1] if lab=='42110' else [0])
            c0=sel[0]
            arm(lab,h,e,vr,nu,un,c0)
        if start==96:
            used.add('41110')
            assert [k[3] for k in piv if k[:3]==('weyl','41110',0)]==[0,1,2,3]
        if x.resume_from:
            used.update(g['highest'] for g in out['groups'])
        if start==100:
            used.update(('41110','42111','44000'))
            # 43000 and 42110 each still have an unselected bound sibling.
            used.difference_update(('43000','42110'))
            def bound(lab):
                nonlocal stage
                stage=('archived normalized frame',lab)
                fp,s=registries[lab]
                h,e,vr,nu=rebind(f,rd,s,lab,binding_stem=fp)
                ids=[('weyl',lab,0,j) for j in range(len(vr))]
                keep=[k for k in ids if k in piv]
                unread=[k for k in ids if k not in set(piv+tops)]
                assert keep and unread
                out['binding_origins'][lab]=fp.name
                out['native_frames'][lab]=dict(sha256=sha(fp),selected_controls=keep,untested=unread)
                try:
                    arm(lab,h,e,vr,nu,unread,controls=keep)
                except RuntimeError as exc:
                    out.setdefault('new_cap_blockers',[]).append(dict(stage=stage,detail=repr(exc)))
                    save()
                used.add(lab)
            for lab in ('41111','42200'):
                bound(lab)
        for attempt in range(4 if start==100 else (3 if x.resume_from else 2)):
            if len(gain)==4:break
            ell=separator(gain,rho)
            if ell is None:
                if start!=100:break
                # If target is already fitted, price an independent complement
                # to obtain a square certificate instead of a rectangular fit.
                V=np.asarray([q[1] for q in gain],dtype=np.int64).reshape(-1,4).T
                j=Q.B.minor(V)
                ell=np.eye(4,dtype=np.int64)[next(i for i in range(4) if i not in j['rows'])]
                if j['rows']:
                    ell[j['rows']]=(-ell@V@Q.T.inverse(V[j['rows']]))%P
                assert not (ell@V%P).any()
            sp=fold(lp,ell@W%P,0)+fold(pt,(-ell@C)%P,0)
            pr=[]
            stage='cost next native frame on target separator'
            for d in A.load(INVENTORY)['inventory']:
                h=tuple(d['highest_weight']);lab=''.join(map(str,h))
                if h[0]!=4 or lab in used or d['left_multiplicity']!=1:continue
                w0=B8.ew(tuple(2*c for c in h))
                n=sum(len(f.poly.get(w0-v,())) for v in f.geo['vweights'])
                if n>13000:continue
                m=sum(B8.weight_multiplicity(h,w)*(len(q)+len(e)) for _,_,w,q,e,_ in sp)
                if m:
                    r=[sum(B8.weight_multiplicity(h,w)*(len(q)+len(e)) for _,_,w,q,e,_ in p) for p in banks]
                    ntest=d['right_multiplicity']-sum(k[:3]==('weyl',lab,0) for k in piv+tops)
                    if ntest:
                        pr.append(dict(entry=d,highest=lab,literal_slice=n,separator_support_proxy=m,
                             actual_four_row_proxy=r,per_normalized_right=sum(r)/ntest,
                             archived_binding=start==100 and lab in registries))
            pr.sort(key=lambda a:(not (start==96 and attempt==0 and a['highest']=='41111'),
                                 not a['archived_binding'],
                                 a['per_normalized_right'],a['separator_support_proxy'],a['highest']))
            out['preflights'].append(dict(separator=ell.tolist(),target=int(ell@rho%P),priced=pr))
            save()
            if not pr:break
            d=pr[0];h=tuple(d['entry']['highest_weight']);lab=d['highest']
            if d['archived_binding']:
                bound(lab)
                continue
            used.add(lab)
            stage=('new exact Weyl native basis',lab)
            root=Path(mkdtemp(prefix=f'p05-d9-panel92-{lab}-'));copy2(solver(root),root/'solve')
            dst=root/lab;dst.mkdir()
            p=dict(highest=lab,exact_character_reference=sha(INVENTORY),
                   entry=d['entry'],literal_cubic_trace_unit=33042)
            try:
                ff,e,_,nn=rd.high('symmetric_traceless',lab)
                assert ff.F.up==f.F.up and len(e)==1
                p['left_archived']=nn['E']
            except (KeyError,StopIteration):
                e,ee=B8.highest(f,h,1,False,dst);p['left']=ee
            vr,nm=B8.highest(f,h,d['entry']['right_multiplicity'],True,dst)
            assert nm['weight_size']==d['literal_slice']
            vr,nu0=B8.orthogonal_highs(f,vr)
            nu=[projection_form(f,v,weyl(f,v)) for v in vr]
            assert nu==nu0['unit_pivots']
            ar=x.out.with_name(x.out.stem+f'-{lab}-binding.tgz')
            with taropen(ar,'w:gz') as gz:
                for fp in sorted(dst.glob('*')):gz.add(fp,arcname=f'{lab}/{fp.name}')
                gz.add(root/'compact.cpp',arcname='compact.cpp')
            p.update(right_highest=nm,normalization=nu0,binding_sha256=sha(ar))
            out['new_bindings'].append(p)
            save()
            try:
                arm(lab,h,e,vr,nu,[('weyl',lab,0,j) for j in range(len(vr))])
            except RuntimeError as exc:
                if not x.resume_from and start!=100:raise
                out.setdefault('new_cap_blockers',[]).append(dict(stage=stage,detail=repr(exc)))
                save()
    except (*ERRORS,CalledProcessError) as exc:
        out['blocker']=dict(stage=stage,detail=repr(exc))
    M=np.asarray([g[1] for g in gain],dtype=np.int64).reshape(-1,4).T
    r=Q.B.minor(M);a=Q.B.minor(np.column_stack((M,rho)))
    out.update(projected_rank=r['rank'],augmented_rank=a['rank'],projected_matrix=M.tolist(),
        pivot_rows=[start+i for i in r['rows']],pivot_ids=[gain[i][0] for i in r['cols']])
    ell=separator(gain,rho)
    if ell is not None:out['separator']=dict(weights=ell.tolist(),target=int(ell@rho%P))
    save()


if __name__=='__main__':
    main()
