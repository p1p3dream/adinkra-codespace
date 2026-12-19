#!/usr/bin/env python3
"""Fresh normalized columns evaluated on two functionals of the final panel."""
from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from tempfile import mkdtemp
from shutil import copy2
from tarfile import open as taropen
from subprocess import CalledProcessError
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel92_95_weyl_roster import (
    A, DOC, P, Q, J, N, B8, Dual, WeylFrame, INVENTORY, context, fold, measure,
    graph, compress, solver, projection_form, weyl, LiteralWeyl, ERRORS, d9, sha,
)
from p05_full32_metric_d9_panel83_grouped_cache import proof_inventory, scalar_measure, mix, bivector_weyl
from p05_full32_metric_d9_panel81_weyl_crosses import restore
from p05_full32_metric_d9_panel100_103_weyl_audit import CARRY100, CROSS100
from p05_full32_metric_b8_traceless_shapovalov import read_highs

AUDIT='830c51da24a05d452e8be9ee37d1b8ab935c73dbdfc7a13dc2893928869c0bfb'
SUPERSEDED='af6947ef9c2a474f7ea442836ca13743839b31c1c4ba77ef4e75c6bb6090a109'
CORRECTED='491df62b0fa187caf2622f68d83641c45d010c721122d9ead7331717012ea6ba'
L=np.array([[1,157,0,0],[6348,0,0,1]],dtype=np.int64)
D410=('weyl','41000',0,0)
FRESH=('42220','43111')


def top_projection(C,U,WR,tau):
    """Apply C to the literal top, not to its coordinate coefficients."""
    assert np.array_equal(C@U%P,WR)
    value=C@(U@tau%P)%P
    assert np.array_equal(value,WR@tau%P)
    return value


def verify_paired_literal(L, W, C, lower, top, projected):
    """A paired nonzero screen only becomes a gain with a full literal read."""
    actual=(W@lower%P-C@top%P)%P
    paired=L@actual%P
    assert np.array_equal(paired,np.asarray(projected,dtype=np.int64))
    return actual


def main():
    cli=ArgumentParser(description=__doc__)
    cli.add_argument('out',type=Path)
    cli.add_argument('--after',type=Path,required=True,
                     help='Reuse the saved literal folds after correcting their top subtraction.')
    cli.add_argument('--tail-after',type=Path,
                     help='Read only the two distinct, still unread legacy/fresh frames.')
    z=cli.parse_args()
    assert not z.out.exists()
    st=monotonic()
    fa=d9('panel100_103_weyl_roster_audit')
    assert sha(fa)==AUDIT
    a=A.load(fa)
    prev=A.load(z.after)
    assert sha(z.after)==SUPERSEDED and prev['parent_audit']==AUDIT
    carry=DOC/'p05_full32_metric_d9_materialized_100_weyl_roster-20261203.json'
    words,y,rows,wr,tops,piv,raw,R,E,U,T,_,W,C,r=context(carry,100)
    t=tuple(map(int,L@r%P))
    assert t==(51509,25820) and Q.B.minor(L)['rank']==2
    old=np.asarray([k['vector'] for k in a['tested']],dtype=np.int64).T
    assert not (L@old%P).any() and Q.B.minor(old)['rank']==2
    wl=[words[i] for i in wr]
    rd=Dual(wl,L@W%P,lambda _:None,check_left=False).reader
    chart=DOC/'p05_full32_metric_top_chart-20261203.json'
    lower,upper=(L@W%P,-L@C%P)
    f0,*_=rd.high('scalar','21111')
    fW=WeylFrame()
    plit,_=LiteralWeyl(fW).packets(A.load(chart)['chart_rows'],range(42))
    fullpack={'direct':N.E.packets(f0,wl),'active':Q.packets(f0,True,wl),'radical':Q.packets(f0,False,wl)}
    fullpack['full']=fullpack['active']+fullpack['radical']
    wp=N.E.packets(fW,wl)
    ids0,idx0,tt0,topref=N.top_system()
    assert [ids0[i] for i in idx0]==tops
    tau={k:tt0[:,i] for i,k in enumerate(ids0)}
    WR=W@R%P
    top_corr={k:top_projection(C,U,WR,v) for k,v in tau.items()}
    states=defaultdict(int)
    tested0={tuple(k['id']) for k in a['tested']}
    old_ids=set(tops+piv)|tested0
    out=dict(schema='p05-d9-final-two-functional-v1',parent_audit=AUDIT,carry=CARRY100,
        cross=CROSS100,prime=P,cap=Q.CAP,rows=rows,separator=L.tolist(),target=t,
        lower_functionals=lower.tolist(),top_functionals=upper.tolist(),top_system=topref,
        unchanged_selected_cells=400,unchanged_capped_unread=['42210','43110','42111'],
        reused_raw_weighted_reads=SUPERSEDED,top_subtraction='C @ (U @ tau), not C @ tau',
        preflight=[],groups=[],tested=[],gains=[],new_bindings=[],certified_bands_limit=12)
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        f=z.out.with_suffix('.tmp')
        f.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
        f.replace(z.out)
    save()

    @lru_cache(None)
    def bank(mode,axis,missing):
        if mode=='weyl':
            return fold(wp,lower[axis],0)+fold(plit,upper[axis],0)
        w=np.zeros(len(wl),dtype=np.int64)
        w[list(missing)]=lower[axis,list(missing)]
        return fold(fullpack[mode],w,0)

    @lru_cache(None)
    def proxy(lab,mode,axis,missing):
        h=tuple(map(int,lab))
        return sum(B8.weight_multiplicity(h,w)*(len(q)+len(e)) for _,_,w,q,e,_ in bank(mode,axis,missing))

    bands=defaultdict(list)
    catalog=proof_inventory()
    for (typ,lab),q in catalog.items():
        for i in range(q['left_count']):
            for j in range(q['right_count']):
                dk=(typ,lab,i*q['right_count']+j) if typ=='scalar' else (typ,lab,i,j)
                for mode in (('direct','active','radical') if typ=='scalar' else ('direct','full')):
                    k=dk if mode=='direct' else (typ,lab,i,j,mode)
                    if k in old_ids or not q['binding_available'] or mode=='direct' and k not in tau:
                        states['unavailable_or_already_selected']+=1
                        continue
                    vs=(raw.get(k,[])+[None]*len(wl))[:len(wl)]
                    cache=np.array([v if v is not None else 0 for v in vs],dtype=np.int64)
                    missing=tuple(tuple(int(u) for u in np.flatnonzero(lower[axis]) if vs[u] is None) for axis in range(2))
                    correction=top_corr[k] if mode=='direct' else np.zeros(4,dtype=np.int64)
                    constant=(lower@cache-L@correction)%P
                    bands[typ,lab,mode,i,missing].append((k,j,constant.tolist()))
    plan=[]
    for (typ,lab,mode,i,miss),rs in bands.items():
        px=[proxy(lab,mode,axis,miss[axis]) for axis in range(2)]
        plan.append(dict(type=typ,highest=lab,mode=mode,left=i,missing=miss,
                         ids=[s[0] for s in rs],rights=[s[1] for s in rs],
                         cached_part=[s[2] for s in rs],proxy=px,kind='archived',binding=catalog[typ,lab]))
    assert D410 not in old_ids and D410 not in tau
    plan.append(dict(type='weyl',highest='41000',mode='weyl',left=0,missing=((),()),ids=[D410],
                     rights=[0],cached_part=[[0,0]],proxy=[proxy('41000','weyl',j,()) for j in range(2)],
                     kind='archived_41000'))
    inv={''.join(map(str,d['highest_weight'])):d for d in A.load(INVENTORY)['inventory']}
    for lab in FRESH:
        d=inv[lab]
        n=d['right_multiplicity']
        assert d['left_multiplicity']==1
        w0=B8.ew(tuple(2*int(x) for x in lab))
        plan.append(dict(type='weyl',highest=lab,mode='weyl',left=0,missing=((),()),
                         ids=[('weyl',lab,0,i) for i in range(n)],rights=list(range(n)),
                         cached_part=[[0,0]]*n,proxy=[proxy(lab,'weyl',j,()) for j in range(2)],
                         kind='new',highest_slice=sum(len(fW.poly.get(w0-v,())) for v in fW.geo['vweights']),
                         inventory=d))
    # Price the shared transpose once per left and mask, not per right.
    for d in plan:
        d['amortized_two_fold_proxy']=sum(d['proxy'])/len(d['ids'])
    plan.sort(key=lambda d:(d['amortized_two_fold_proxy'],sum(d['proxy']),d['type'],d['highest'],d['mode'],d['left']))
    out['preflight']=plan
    out['inventory_counts']=dict(bands=len(plan),**states)
    save()
    independent=[]
    attempted=set()
    seen=set()
    def result():
        mat=np.array([v for _,v in independent],dtype=np.int64).reshape(-1,2).T
        return mat,Q.B.minor(mat)['rank'],Q.B.minor(np.column_stack((mat,t)))['rank']

    def rankit(d, vals, literal=None):
        for k,v in zip(d['ids'],vals,strict=True):
            assert tuple(k) not in seen
            seen.add(tuple(k))
            out['tested'].append(dict(id=k,quotient=v))
            if any(v):
                if literal is None or tuple(k) not in literal:
                    out.setdefault('pending_literal_nonzero',[]).append(dict(id=k,quotient=v))
                    continue
                lo,hi=literal[tuple(k)]
                verify_paired_literal(L,W,C,lo,hi,v)
            m,rk,ar=result()
            if Q.B.minor(np.column_stack((m,v)))['rank']>rk:
                independent.append((k,v))
                m,rk,ar=result()
                out['gains'].append(dict(id=k,quotient=v,total_rank=rk+2,augmented_rank=ar+2,
                                         target_membership=rk==ar))
        save()

    # Record vanishing weight support algebraically, not as a contraction.
    for d in plan:
        if not any(d['proxy']):
            rankit(d,d['cached_part'])
    # Price unmatched archived families first; reserve the distinct 41000 frame.
    rest=[d for d in plan if any(d['proxy'])]
    # The contracted missing-cell sums are valid. Only the numerical top
    # offset was wrong. Import the original contraction without recomputing it.
    a0,=prev['groups']
    frame=(a0['type'],a0['highest'],a0['mode'])
    d0=next(d for d in rest if tuple(d[k] for k in ('type','highest','mode'))==frame
            and d['left']==a0['left'] and list(map(list,d['ids']))==a0['ids'])
    pf0=next(d for d in prev['preflight'] if d['ids']==a0['ids'])
    assert [list(m) for m in d0['missing']]==pf0['missing']
    for j,b in enumerate(a0['axes'],1):
        assert sha(z.after.with_name(z.after.stem+f'-band0-L{j}-dots.json'))==b['literal_dot_table']
    Z0=np.asarray([b['values'] for b in a0['axes']],dtype=np.int64).T
    v0=(Z0+np.array(d0['cached_part']))%P
    out['corrected_saved_21111']=dict(ids=d0['ids'],raw_two_folds=Z0.tolist(),offset=d0['cached_part'],corrected=v0.tolist())
    rankit(d0,v0.tolist())
    attempted.add(frame)
    acquired={frame[0]}
    if z.tail_after:
        assert sha(z.tail_after)==CORRECTED
        saved=A.load(z.tail_after)
        assert saved['reused_raw_weighted_reads']==SUPERSEDED
        assert saved['projected_rank']==2 and saved['augmented_rank']==3
        out['continued_from']=CORRECTED
        out['no_previous_physical_reads_replayed']=True
        old={tuple(d['id']):d['quotient'] for d in saved['tested']}
        assert all(v==[0,0] for v in old.values()) and seen<=set(old)
        for k,v in old.items():
            if k not in seen:out['tested'].append(dict(id=k,quotient=v))
        seen.update(old)
        todo=[d for d in rest if (d['highest'],d['mode']) in {('22000','direct'),('42220','weyl')}
              and (d['highest']!='22000' or d['type']=='symmetric_traceless')]
        assert len(todo)==2
        for d in todo:assert not set(d['ids'])&seen
    else:
        todo=[]
    for n in range(len(todo) if z.tail_after else out['certified_bands_limit']):
        mat,rk,ar=result()
        if rk==ar or out.get('pending_literal_nonzero'):break
        pending=[d for d in rest if (d['type'],d['highest'],d['mode']) not in attempted]
        if not pending:break
        if z.tail_after:
            d=todo[n]
        elif n<2:
            ds=[d for d in pending if d['kind']=='archived' and d['type'] not in acquired]
            d=min(ds or pending,key=lambda d:d['amortized_two_fold_proxy'])
        elif n==2:
            d=next((d for d in pending if d['kind']=='archived_41000'),pending[0])
        elif n==8:
            d=next((d for d in pending if d['kind']=='new'),pending[0])
        else:
            d=pending[0]
        tag=(d['type'],d['highest'],d['mode'])
        attempted.add(tag)
        acquired.add(d['type'])
        typ,lab,mode=tag
        h=tuple(map(int,lab))
        g=dict(type=typ,highest=lab,mode=mode,left=d['left'],ids=d['ids'],axes=[])
        out['groups'].append(g)
        save()
        stage='native frame'
        try:
            if d['kind']=='archived_41000':
                f=fW
                ri,nu,s=restore(f)
                ff,le,_,q=rd.high('symmetric_traceless',lab)
                assert q['E']==s['reused_left_highest'] and f.F.up==ff.F.up
                g['normalization']=dict(archive=s['right_highest'],unit_norms=nu,left=q['E'])
            elif d['kind']=='new':
                f=fW
                root=Path(mkdtemp(prefix=f'p05-d9-final-two-{lab}-'))
                copy2(solver(root),root/'solve')
                dst=root/lab
                dst.mkdir()
                le,e=B8.highest(f,h,1,False,dst)
                vr,m=B8.highest(f,h,len(d['ids']),True,dst)
                assert m['weight_size']==d['highest_slice']
                ri,p=B8.orthogonal_highs(f,vr)
                q=z.out.with_name(z.out.stem+f'-{lab}-binding.tgz')
                with taropen(q,'w:gz') as tar:
                    for p0 in sorted(dst.glob('*')):tar.add(p0,arcname=f'{lab}/{p0.name}')
                    tar.add(root/'compact.cpp',arcname='compact.cpp')
                g['normalization']=dict(left=e,right=m,gram=p,binding=sha(q))
                out['new_bindings'].append(g['normalization'])
            else:
                if (typ,lab)==('symmetric_traceless','22000') and z.tail_after:
                    f=rd.b.reader.frame(typ)
                    proof=rd.b.reader.s2[lab]
                    payload=next(t.parent for t in Path('/tmp').glob(f'p05*/{lab}/E-highest.out')
                                 if sha(t)==proof['E']['output_sha256'] and t.with_name('R-highest.out').exists()
                                 and sha(t.with_name('R-highest.out'))==proof['R']['output_sha256'])
                    le,orig=read_highs(payload,h,f,proof)
                    ri,norm=B8.orthogonal_highs(f,orig)
                    assert len(le)==1 and len(ri)==2
                    assert [(a['left'],a['right']) for a in proof['normalized_projection_pairings']]==[(0,0),(0,1)]
                    q=dict(E=proof['E']['output_sha256'],R=proof['R']['output_sha256'],copy_normalization=norm,
                           archived_orthogonal_convention=True)
                else:
                    f,le,ri,q=rd.high(typ,lab)
                g['normalization']=q
            vr=[ri[j] for j in d['rights']]
            zz=weyl if typ!='two_form' else bivector_weyl
            if typ!='scalar':
                if typ=='symmetric_traceless' and mode=='full':
                    p0=q['copy_normalization']
                    iv=Q.T.inverse(np.array(p0['change_matrix'],dtype=np.int64))
                    vr=[mix(ri,iv[j]) for j in d['rights']]
                    assert [p0['original_highest_copy_gram'][j][j] for j in d['rights']]==[projection_form(f,v,zz(f,v)) for v in vr]
                norms=[projection_form(f,v,zz(f,v)) for v in vr]
                assert all(norms)
                g['native_norms']=norms
            for i in range(2):
                stage=f'L{i+1} folded read'
                cell=dict(functional=i+1)
                g['axes'].append(cell)
                pp=bank(mode,i,d['missing'][i])
                p,src=compress(pp,h,emit=True,nrows=1,work_cap=Q.CAP)
                if not src:
                    cell.update(values=[0]*len(vr),empty_support=True)
                else:
                    pk=[(0,w,w,dict(q1),dict(e0[0]),()) for w,q1,e0 in src]
                    pl=Q.FactoredPlan(f,h,{k[2] for k in pk})
                    gr=graph(pl,pk)
                    dots=z.out.with_name(z.out.stem+f'-band{n}-L{i+1}-dots.json')
                    if typ=='scalar':
                        scalar_measure(f,pl,pk,gr,le[d['left']],vr,d['ids'],
                                       sum(p['arithmetic_work']),cell,save,dots)
                    else:
                        measure(f,pp,[1],h,le[d['left']],vr,norms,d['ids'],cell,save,dots,
                                prepared=(p,pk,pl,gr),weyl_form=zz)
                if 'values' not in cell:
                    raise RuntimeError(cell.get('blocker'))
                cell['with_cache']=((np.array(cell['values'])+np.array(d['cached_part'])[:,i])%P).tolist()
                save()
            rankit(d,np.array([a['with_cache'] for a in g['axes']]).T.tolist())
        except (*ERRORS,CalledProcessError) as exc:
            g['blocker']=dict(stage=stage,detail=repr(exc))
            save()
    matr,rk,ar=result()
    out.update(projected_rank=rk+2,augmented_rank=ar+2,quotient_matrix=matr.tolist(),independent_ids=[k for k,v in independent],
               target_membership=rk==ar,full_rank_four=rk==2)
    save()


if __name__=='__main__':
    main()
