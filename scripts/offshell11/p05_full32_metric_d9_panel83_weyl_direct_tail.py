#!/usr/bin/env python3
"""Read only direct 41000 copy 1 and the missing weighted 40000 pivot."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel81_weyl_crosses import (
    DOC,A,B,N,P,Q,J,B8,Dual,WeylFrame,weyl,restore,H,measure,fold,compress,inputs,load,
    graph,projection_form,Budget,ERRORS)
from p05_full32_metric_d9_panel83_grouped_cache import d9,sha,join

PARENT='3c6b3cfbe378c526eea865ca69ecfead462f4e29a4e7fc750a426e1211ee197f'
AUDIT='cce3df71a5fa1855c8bc4008d6567561e5c7c0aecd7dffd446921afba4d8944e'
D1=('weyl','41000',0,1)
OLD=('weyl','40000',0,0)


def plan_packets(f,pp,w,h):
    q,src=compress(fold(pp,w,0),h,emit=True,nrows=1,work_cap=Q.CAP)
    pk=[(0,w,w,dict(q),dict(e[0]),()) for w,q,e in src]
    pl=Q.FactoredPlan(f,h,{r[2] for r in pk})
    g=graph(pl,pk)
    return q,pk,pl,g


def signed_control(f,plan,pk,band,rv,rhs,nu,cc):
    for w,pp in band.items():
        ns=plan.nodes[w]
        G=plan.G[w]
        for p in pp:
            v0=np.array([rhs.get(j,{}).get(p,0) for j in ns],dtype=np.int64)
            v=G@v0%P
            nz=np.flatnonzero(v)
            if not len(nz):continue
            k=int(nz[0])
            j=ns[k]
            q=pk[p][3]
            polar=weyl(f,{(*a,i):c*d%P for a,c in q.items() for i,d in f.polar.items()})
            rs=[]
            m=j
            while plan.path[m][1]>=0:
                _,m,g=plan.path[m]
                rs.append(g)
            z=rv
            for k0 in reversed(rs):
                t={}
                for b,c in z.items():
                    go=f.act(b,-Q.B.ROOTS[k0])
                    cc.meter('literal_right_sign_transitions',len(go))
                    for m,s in go.items():Q.B.push(t,m,c*s)
                z=t
            cc.meter('literal_right_sign_dot',len(polar))
            literal=projection_form(f,polar,z)
            assert literal==int(v[k])*nu%P and literal
            return dict(node=j,packet=p,uncut_native_pair=literal,after_norm=int(v[k]),
                        norm=nu,root_path=list(reversed(rs)))
    return None


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    x=ap.parse_args()
    assert not x.out.exists()
    st=monotonic()
    f0=d9('panel83_weyl41000_direct'); qa=d9('panel83_weyl41000_direct-audit')
    assert sha(f0)==PARENT and sha(qa)==AUDIT
    r=A.load(f0)
    assert r['alpha']==[0,28085] and r['beta']==[0,7797]
    assert r['lower'][0]['z']==0
    ell=np.array(r['lower_weights'],dtype=np.int64)
    _,_,_,W,rr,raw,piv,G,K,_=load()
    boards=join(raw)
    assert not (ell@K%P).any() and J.determinant(G,P)*8949%P==16507
    use=np.flatnonzero(ell)
    old=raw[OLD]
    absent=[int(i) for i in use if old[i] is None]
    contribution=int(sum(c*int(ell[i]) for i,c in enumerate(old) if c is not None)%P)
    words,_=inputs()
    wl=[words[i+42] for i in use]
    wl0=[words[i+42] for i in absent]
    out=dict(schema='p05-d9-panel83-direct-weyl-tail-v1',prior=PARENT,prior_audit=AUDIT,
        target=34630,unit83=62750,prime=P,cap=Q.CAP,copy=D1,pivot=OLD,alpha=28085,beta=7797,
        cache_ledgers=boards,old_cached_cells=[(42+i,c) for i,c in enumerate(old) if c is not None],
        old_folded_contribution=contribution,old_missing_weighted_rows=[42+i for i in absent],
        no_upper_source_or_full_panel_replay=True,no_older_direct_copy0_replay=True)
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        tmp=x.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n');tmp.replace(x.out)
    save()
    stage='copy 1: rehydrate packet and check saved left table'
    try:
        f=WeylFrame()
        hi,nu,manifest=restore(f)
        assert nu==r['native_right_norms'] and r['left_highest']==manifest['reused_left_highest']
        pp=N.E.packets(f,wl)
        v,pk,pl,g=plan_packets(f,pp,ell[use],H)
        l=r['lower'][0]
        assert v['compressed_packet_digest']==l['packet_sha256']
        assert sum(v['arithmetic_work'])==l['preparation'] and len(g[1])==l['graph_nodes']
        path=f0.with_name(f0.stem+'-lower0-dots.json')
        assert sha(path)==l['literal_dot_table']
        ds={(j,p):v for j,p,v in A.load(path)}
        assert len(ds)==l['fused_progress']['nonzero_dots']
        assert all(p in g[0][pl.path[j][0]] and j in pl.nodes[pk[p][2]] for j,p in ds)
        # The left table and packet setup were already charged on copy 0.
        # Keep them for a conservative shared transaction budget; the
        # earlier right contraction and normalization are not replayed.
        pre=l['charged']-sum(l['meter'].get(k,0) for k in
                             ('right_native_pairing','right_predecessor_root_tests',
                              'right_seed_assembly','right_transpose_transitions'))
        c=Budget(pre)
        out.update(copy1=dict(saved_dots=sha(path),saved_packet_hash=v['compressed_packet_digest'],
                              native_norm=nu[1],paths=len(g[1]),charged_prefix=pre))
        stage='copy 1: only its forward right descent'
        save()
        rhs,rp=B.factored_read_right(f,pl,hi[1],pk,Q.CAP-c.used,weyl_form=weyl)
        assert rp['full_highest_norm']==nu[1]
        c.meter('copy1_right_forward',rp['moves'])
        c.meter('saved_left_dot_pairing',len(ds))
        s1=sum(x*rhs.get(j,{}).get(p,0) for (j,p),x in ds.items())%P
        chk=signed_control(f,pl,pk,g[0],hi[1],rhs,nu[1],c)
        out['copy1'].update(proof=rp,independent_signed_right_edge=chk,charged=c.used,meter=c.note(),s1=s1)
        save()
        stage='40000: only unread weighted direct lower complement'
        if absent:
            ff,e,hh,info=Dual(wl0,ell[absent][None,:],lambda _:None,check_left=False).reader.high(*OLD[:2])
            native=projection_form(ff,hh[0],weyl(ff,hh[0]))
            ref=DOC/'p05_full32_metric_b8_curvature_pilot-20261203.json'
            p0=A.load(ref)
            assert native==p0['right']['full_highest_norm']!=0
            p1=N.E.packets(ff,wl0)
            prep,pk,pl,g=plan_packets(ff,p1,ell[absent],(4,0,0,0,0))
            a0={}
            out['old_complement']=dict(native_norm=native,binding=info,archive_sha256=sha(ref),
                supported_words=len(absent),raw_packets=len(p1),compressed_packets=len(pk),
                preparation=sum(prep['arithmetic_work']),weighted_exterior=prep['multiplicity_weighted_entries_after'][0],
                graph_nodes=len(g[1]),axis=a0)
            save()
            measure(ff,p1,ell[absent],(4,0,0,0,0),e[0],[hh[0]],[native],[OLD],a0,save,
                    x.out.with_name(x.out.stem+'-old-complement-dots.json'),prepared=(prep,pk,pl,g))
            if 'values' not in a0:return
            n0=a0['values'][0]
        else:
            n0=0
        m=(contribution+n0)%P
        z=(s1-7797-28085*m)%P
        out.update(missing_complement_value=n0,m=m,z=z)
        if z:
            b=34630*pow(z,-1,P)%P
            assert b*z%P==34630
            out['unit84']=dict(value=62750*z%P,coefficient=b,scope='natural 0..83',
                               literal_common_carry_materialized=False)
    except ERRORS as e:
        out['blocker']=dict(stage=stage,detail=repr(e))
    save()


if __name__=='__main__':
    main()
