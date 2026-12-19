#!/usr/bin/env python3
"""Replace the blocked 31111 pivot and test one last row on the alternate basis."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_single_transverse75 import (
    A,B,J,N,P,Q,ERRORS,inputs,Dual,old,load_fixed,T,F,inputs_fixed,PIVOT,P75,
    fixed,Compressed,mix,left_transpose)

ONE='f047d5032ec22f5471ac050d5a03edd802708c8910f07abebe1922017674b246'
ONEA='8269d99d7045df5669798580339f79286eed3bd5052dbaccfed098ca1d77a8f5'
V=(T,'31111',0,1,'full')
NEW=(T,'31111',0,2,'full')
C=(F,'31100',0,1)
A0=11107
A75=34532
K73=56144
X=21091
Z=62939
D=16953
LAMBDA=47512
SOURCE=35877
AUG=33496


def literal_file():
    d=Q.DOC/'p05_full32_metric_d9_genuine_single_transverse75-20261203'
    pl=[d.with_name(d.name+'-ledger.json'),d.with_suffix('.json')]
    assert list(map(N.W.digest,pl))==[ONE,ONEA]
    return tuple(map(A.load,pl))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    st=monotonic()
    one,oa=literal_file()
    fo,fa=old()
    tr,ta,_=fixed()
    _,b,m,_=load_fixed()
    r72,ra=inputs_fixed()
    assert 'T_of_31111' not in one and ra['unit']==55194
    assert fa['subset_unit']==A0
    q=next(e for e in one['attempts'] if e['id']==list(V))
    assert (q['q72']['corrected'],q['T']['corrected'])==(X,Z)
    g=next(e for e in tr['columns'] if e['terms']==[[list(P75),1]])['values']
    assert g=={'72':0,'73':K73,'75':51186}
    assert g['75']==D*K73%P
    assert LAMBDA==Z*pow(X,-1,P)%P
    assert A0*X*K73%P==A75
    assert SOURCE==(61154-D*64740-LAMBDA*61550)%P
    assert AUG==A75*SOURCE%P
    W=np.asarray(fo['reduced_functionals'],dtype=np.int64)
    Wt=(W[3]-D*W[1])%P
    S=(Wt-LAMBDA*W[0])%P
    assert Wt.tolist()==one['t_functional']
    ids,ip,Tc,_=N.top_system()
    ix={k:i for i,k in enumerate(ids)}
    top=[ids[i] for i in ip]
    raw={tuple(k):v for k,v in b['raw_cache']}
    tau=lambda k:Tc[:,ix[k]] if len(k)<5 else np.zeros(42,dtype=np.int64)
    def dot(w,k):
        v=raw.get(k)
        u=np.flatnonzero(w)
        if v is not None and all(v[j] is not None for j in u):
            return int(w[u]@np.asarray([v[j] for j in u],dtype=np.int64)%P)
    def corrected(w,k):
        x=dot(w,k)
        z=[dot(w,top[j]) for j in np.flatnonzero(tau(k))]
        if x is not None and all(c is not None for c in z):
            return (x-sum(c*int(d) for c,d in zip(z,(x for x in tau(k) if x),strict=True)))%P
    assert dot(S,C)==35504 and corrected(S,C)==0
    assert dot(Wt,C)==35504 and dot(W[0],C)==0
    ctl=[dict(id=top[j],coefficient=int(tau(C)[j]),folded=dot(S,top[j])) for j in np.flatnonzero(tau(C))]
    oldrows=[*range(72),74]
    path75=[*oldrows,72,73]
    path76=[*path75,75]
    sign=lambda q:(-1)**sum(i>j for n,i in enumerate(q) for j in q[n+1:])
    assert sign(path75)==sign(path76)==1
    out=dict(schema='p05-d9-alternative-final75-v1',anchor=ONE,prime=P,
             pre_31111_unit=A0,alt_pivots=[V,P75],alt_pivot_vs=[X,Z],alt_pivot_g=[0,K73,0],
             q75_minus_q73_slope=D,q72_slope=LAMBDA,retained_unit=A75,
             selected_span_target_residue=SOURCE,selected_span_augmented_unit=AUG,
             selected_row_order=path75,full_row_order=path76,sign75=sign(path75),sign76=sign(path76),
             s_functional=S.tolist(),raw_corrected_control=dict(id=C,raw=35504,corrected=0,top_correction=ctl),
             old_expensive_c=PIVOT,old_expensive_c_untouched=True,
             no_source_top_or_completed_replay=True)
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        u=a.out.with_suffix('.tmp');u.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        u.replace(a.out)
    def promote(k,z):
        assert z
        out.update(unit76=A75*z%P,pivot=k,rank_entry_76=z,new_modular_coefficient=SOURCE*pow(z,-1,P)%P,
                   verified_natural_rows=list(range(76)))
        save()
    # Union joins of completed residues. Distinct row screens for the
    # same genuine normalized ID may fill one another, but a capped or
    # factor-pair member is never treated as an individual completed cell.
    cache={}
    direct_scans=[]
    def note(key,x,t,source):
        v=cache.setdefault(key,{'sources':[]})
        for j,u in (('q72',x),('T',t)):
            if u is not None:
                assert j not in v or v[j]==u
                v[j]=u
        v['sources'].append(source)
    for k in raw:
        q0,t0=corrected(W[0],k),corrected(Wt,k)
        if q0 is not None or t0 is not None:note(k,q0,t0,'literal panel')
    for l in b['attempts']+fo['attempts']:
        if 'projected' in l:
            x=l['projected']
            note(tuple(l['id']),x[0],(x[3]-D*x[1])%P,'archived four-fold')
    for l in r72['attempts']:
        if 'corrected' in l:note(tuple(l['id']),l['corrected'],None,'single row 72')
    for l in one['attempts']:
        k=tuple(l['id'])
        note(k,l.get('q72',{}).get('corrected'),l.get('T',{}).get('corrected'),'single T')
    for l in tr['columns']:
        x=l['values']
        t=(x['75']-D*x['73'])%P if all(j in x for j in ('73','75')) else None
        if len(l['terms'])==1 and l['terms'][0][1]==1:
            note(tuple(l['terms'][0][0]),x.get('72'),t,'triangular continuation')
        elif '72' in x and t is not None:
            z=(t-LAMBDA*x['72'])%P
            direct_scans.append(dict(terms=l['terms'],q72=x['72'],T=t,S=z))
    out['combined_ledger_records']=dict((str(k),v) for k,v in cache.items())
    out['read_pair_scan']=[dict(id=k,**v,S=(v['T']-LAMBDA*v['q72'])%P)
                           for k,v in cache.items() if 'q72' in v and 'T' in v]
    out['combination_scan']=direct_scans
    save()
    for q in out['read_pair_scan']:
        if q['S']:
            promote(q['id'],q['S'])
            return
    for q in direct_scans:
        if q['S']:
            promote(q['terms'],q['S'])
            return
    attempted={tuple(r['id']) for s in (b,fo,r72,one) for r in s['attempts']}
    attempted|={tuple(k) for r in tr['columns'] for k,c in r['terms']}
    attempted|={tuple(k) for k in b['old_kernel_pivots']}
    assert NEW not in attempted and NEW not in top and NEW not in cache
    words,_=inputs()
    U=np.flatnonzero(S)
    d=Compressed([words[42+j] for j in U],S[None,U],(1,),lambda k:[dot(S,k)])
    out['new_test']=dict(id=NEW,materially_different='single 3-row combination before shared polynomial compression')
    save()
    try:
        f,lo,hi,n,(pp,prep),_=d.prep(NEW)
        norm=n['copy_normalization']
        B0=np.asarray(norm['change_matrix'],dtype=np.int64)
        coeff=Q.T.inverse(B0)[NEW[3]]
        raw_right=mix(hi,coeff)
        declared=norm['original_highest_copy_gram'][NEW[3]][NEW[3]]
        out['new_test'].update(preparation=prep,norm=declared,
                               normalization=n,raw_from_orthogonal=coeff.tolist(),
                               exterior_highest_nnz=len(lo[0]),right_highest_nnz=len(raw_right))
        save()
        print('one new raw-normalized copy',NEW,prep['pre_moves'],len(raw_right),flush=True)
        assert pp and prep['pre_moves']<Q.CAP
        plan=Q.FactoredPlan(f,tuple(map(int,NEW[1])),{p[2] for p in pp})
        rhs,r=B.S.full_right(f,plan,raw_right,pp,Q.CAP-prep['pre_moves'])
        assert r['norm_inverse']==pow(declared,-1,P)
        elapsed=prep['pre_moves']+r['moves']
        out['new_test']['right']=r
        out['new_test']['abstract_gram_work']=plan.work
        save()
        e,l=left_transpose(f,plan,[lo[0]],pp,rhs,Q.CAP-elapsed)
        assert elapsed+l['moves']<=Q.CAP
        x=e[0]
        out['new_test'].update(left=l,raw=x,corrected=x,total_moves=elapsed+l['moves'])
    except ERRORS as exc:
        out['new_test']['blocker']=repr(exc)
        save()
        print(out['new_test']['blocker'],flush=True)
        return
    if x:
        promote(NEW,x)
        print('unit76',out['unit76'],flush=True)
    else:
        out['bounded_zero_not_an_image_exclusion']=True
        save()
        print('tested S is zero mod prime',flush=True)


if __name__=='__main__':
    main()
