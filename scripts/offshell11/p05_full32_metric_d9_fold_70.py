#!/usr/bin/env python3
"""Extend the fixed 71-row square only on its missing natural row 70."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import gzip
import json
import resource

import numpy as np

from p05_full32_metric_d9_disjoint_panels import A,B,J,N,P,Q,TARGET,Panel
from p05_full32_metric_d9_fold_64_66 import Dual

PANEL='ca5b9935f98af55ba3fa499a8652f05c2168cba95994cd8f6e2e6ca6efdc6e17'
LEDGER='5ed32a2c6ea5e455ff07780979af1ee89b6a3f060afa8636d7aca688385153af'
ERRORS=(AssertionError,RuntimeError,StopIteration,ValueError,KeyError,IndexError)


def archived():
    name='p05_full32_metric_d9_genuine_panel68_joint-20261203'
    paths=[Q.DOC/(name+ext) for ext in ('.json','-ledger.json')]
    assert list(map(N.W.digest,paths))==[PANEL,LEDGER]
    return A.load(paths[0])['panels'][0],A.load(paths[1])


def inputs():
    chart=Q.DOC/'p05_full32_metric_d9_compact_full_chart-20261203-ledger.json.gz'
    target=Q.DOC/'p05_full32_metric_d9_genuine_53_chart-20261203-target.json'
    assert N.W.digest(chart)==B.CHART and N.W.digest(target)==TARGET
    co=json.loads(gzip.decompress(chart.read_bytes()))['coordinate_rows']
    t=A.load(target)['targets']
    assert [a['coordinate'] for a in t]==co
    return {j:tuple(c['word']) for j,c in enumerate(co) if c['kind']=='quotient'}, np.asarray(
        [u['raw_source_mod_prime'] for u in t],dtype=np.int64)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('--resume-from',type=Path)
    args=p.parse_args()
    assert not args.out.exists()
    st=monotonic()
    a,l=archived()
    words,y=inputs()
    ground,ip,T,_=N.top_system()
    idx={k:i for i,k in enumerate(ground)}
    top=[ground[i] for i in ip]
    tau=lambda k:T[:,idx[k]] if len(k)<5 else np.zeros(42,dtype=np.int64)
    raw={tuple(k):{42+j:v for j,v in enumerate(r) if v is not None} for k,r in l['raw_cache']}
    g=a['subset_corrected_kernel_square']
    assert J.determinant(np.asarray(g,dtype=np.int64),P)*8949%P==a['subset_unit']==25482
    ids=list(map(tuple,a['subset_kernel_pivots']))
    rows=[j for j in a['subset_row_ids'] if j>=42]
    L=np.r_[-np.asarray(l['old_row_elimination'][2],dtype=np.int64),0,0,1,0]%P
    use=(42+np.flatnonzero(L)).tolist()
    w=L[[i-42 for i in use]]
    assert rows==[*range(42,70),71]
    # On the 71-square all three added corrected columns also pair to zero.
    def dot(k):
        v=raw.get(k,{})
        if all(j in v for j in use):
            return [int(w@np.asarray([v[j] for j in use],dtype=np.int64)%P)]
    def proj(k):
        return (dot(k)[0]-sum(int(tau(k)[j])*dot(top[j])[0]
                               for j in np.flatnonzero(tau(k))))%P
    for j,k in enumerate(ids):
        assert not proj(k)
    visited={tuple(r['id']) for r in l['attempts']}.union(ids,top)
    for rec in l['attempts']:
        if 'projected' in rec:
            assert proj(tuple(rec['id']))==rec['projected'][2]==0
    assert a['residual_after_subset_lift']==[0,0,6380,0]
    assert a['subset_row_ids']==[*range(70),71]
    # One genuinely nonzero cached raw value checks the dual orientation,
    # independently of the vanishing corrected read.
    ctrl=('symmetric_traceless','22111',0,7)
    assert ctrl not in top and dot(ctrl)==[65129]
    dual=Dual([words[j] for j in use],w[None,:],dot)
    out=dict(schema='p05-d9-genuine-fold-70-v1',parent=PANEL,parent_ledger=LEDGER,target_sha256=TARGET,
             chart_sha256=B.CHART,retained_rows=a['subset_row_ids'],row=70,fold_rows=use,fold_weights=w.tolist(),
             prime=P,old_unit=25482,residual=6380,attempts=[],literal_reads=[],panel_passed_by_unit=False,
             no_source_or_top_replay=True)
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        z=args.out.with_suffix('.tmp')
        z.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        z.replace(args.out)
    resume=args.resume_from
    if resume:
        old=A.load(resume)
        assert all(old[j]==out[j] for j in ('parent','parent_ledger','fold_rows','fold_weights'))
        out=old
        assert out['folded_unit_72'] and not out['panel_passed_by_unit']
        for r in out['literal_reads']:
            v=raw.setdefault(tuple(r['id']),{})
            for i,d in zip(r['rows'],r['values'],strict=True):
                assert i not in v
                v[i]=d
        out['resumed_from']=N.W.digest(resume)
    else:
        save()
        c,v=dual.evaluate(ctrl)
        assert c==dot(ctrl)
        out['cached_dual_sign_check']=dict(id=ctrl,value=c[0],projected=proj(ctrl),proof=v)
        save()
        print('checked cached sign on raw',ctrl,c,flush=True)
    todo=[
        ('symmetric_traceless','22111',1,3),('symmetric_traceless','22111',0,3),
        ('symmetric_traceless','22111',1,5),('symmetric_traceless','22111',0,5),
        ('symmetric_traceless','22111',1,6),('symmetric_traceless','22111',0,6),
        ('two_form','31100',0,1,'full'),('symmetric_traceless','21111',0,1,'full'),
        ('symmetric_traceless','22210',0,0,'full'),('symmetric_traceless','22211',0,0,'full'),
        ('two_form','31100',0,2,'full'),('two_form','31110',0,0,'full'),
        ('two_form','33100',0,0,'full'),('symmetric_traceless','32100',0,0,'full'),
        ('symmetric_traceless','31111',0,1,'full'),('symmetric_traceless','31110',1,2,'full'),
        ('scalar','22000',0),('symmetric_traceless','22000',0,0),('symmetric_traceless','22000',0,1),
        ('scalar','21111',0),('symmetric_traceless','21111',0,3),
    ]
    if resume:
        todo=[tuple(out['selected']['id'])]
    for k in todo:
        if resume:
            rec=out['selected']
            got=[rec['raw_folded']]
            q=rec['projected']
        else:
            if k in visited:
                continue
            visited.add(k)
            rec=dict(id=k)
            try:
                dj=np.flatnonzero(tau(k))
                controls=[dict(id=top[j],coefficient=int(tau(k)[j]),folded=dot(top[j])[0]) for j in dj]
                try:
                    got,stamp=dual.evaluate(k)
                except RuntimeError:
                    # An unchanged failed contraction must not be retried.
                    raise
                q=(got[0]-sum(r['coefficient']*r['folded'] for r in controls))%P
                rec.update(raw_folded=got[0],proof=stamp,top_correction=controls,projected=q)
            except ERRORS as ex:
                rec['blocker']=repr(ex)
            out['attempts'].append(rec)
            save()
            print(k,rec.get('projected'),rec.get('blocker'),flush=True)
        if not rec.get('projected'):
            continue
        unit=25482*q%P
        coeff=6380*pow(q,-1,P)%P
        out.update(folded_unit_72=True,append_unit=unit,natural_unit=-unit%P,selected=rec,
                   solution_new_coefficient=coeff,ordering_swaps=1)
        assert q*coeff%P==6380
        save()
        print('unit72 in natural order',out['natural_unit'],flush=True)
        # Off-block cells are now required for the active natural carry.
        # Folded row 70 itself is reconstructed rather than read a second time.
        def cp(record):
            out['literal_reads'].append(record)
            save()
        panel=Panel(words,42,72,raw,cp)
        panel.limit_words=4
        try:
            panel.read_indices(k,rows)
        except ERRORS as ex:
            out['carry_blocker']=dict(stage='new column natural prefix plus row 71',
                                      id=k,missing=[i for i in rows if i not in raw.get(k,{})],detail=repr(ex))
            save()
            return
        cr=np.asarray([raw[k][j] for j in rows],dtype=np.int64)
        djs=np.flatnonzero(tau(k))
        for j in djs:
            assert all(i in raw[top[j]] for i in rows)
            cr=(cr-int(tau(k)[j])*np.array([raw[top[j]][i] for i in rows],dtype=np.int64))%P
        raw[k][70]=(got[0]+int(np.asarray(l['old_row_elimination'][2],
                         dtype=np.int64)@np.asarray([raw[k][j] for j in range(42,68)])))%P
        new70=(raw[k][70]-sum(int(tau(k)[j])*raw[top[j]][70] for j in djs))%P
        old70=np.array([raw[v][70]-sum(int(tau(v)[j])*raw[top[j]][70]
                    for j in np.flatnonzero(tau(v))) for v in ids],dtype=np.int64)%P
        M=np.column_stack((g,cr))
        M=np.vstack((M,np.r_[old70,new70]))[list(range(28))+[29,28]]
        assert J.determinant(M,P)*8949%P==out['natural_unit']
        bg=np.asarray(a['subset_raw_top_coefficients_mod_prime'],dtype=np.int64)+sum(
            (d*tau(k) for k,d in zip(ids,a['subset_kernel_coefficients_mod_prime'],strict=True)),
            start=np.zeros(42,dtype=np.int64))
        c0=np.asarray(a['subset_kernel_coefficients_mod_prime'],dtype=np.int64)
        c1=(c0-(Q.T.inverse(np.asarray(g,dtype=np.int64))@cr%P)*coeff)%P
        ct=np.r_[c1,coeff]
        ids.append(k)
        b1=(bg-sum((int(d)*tau(k) for k,d in zip(ids,ct,strict=True)),start=np.zeros(42,dtype=np.int64)))%P
        assert np.array_equal((M@ct)%P,(M@np.r_[c0,0]+6380*np.eye(30,dtype=np.int64)[28])%P)
        out.update(panel_passed_by_unit=True,stop=72,columns_verified=ids,
                   carried_basis=dict(btop=b1.tolist(),kernel_coefficients=ct.tolist(),
                   corrected_kernel_square=M.tolist(),kernel_pivots=ids,unit=out['natural_unit'],
                   raw_cache=[(j,[v.get(i) for i in range(42,72)]) for j,v in raw.items()]))
        save()
        return
    out['measured_blocker']='bounded named candidate screen exhausted'
    save()

if __name__=='__main__':
    main()
