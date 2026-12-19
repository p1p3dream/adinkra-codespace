#!/usr/bin/env python3
"""Search triangular minors without reading either cross of the 31111 pivot."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_fold_row72_first import A,B,J,N,P,Q,ERRORS,inputs,Dual,old,load_fixed,T,F,S,TARGET
from p05_full32_metric_d9_fold_72_75 import cost_profile

ROW72='13188ba5502c560f1dcb2ab0bea513975daae8bfd2e461e604987739bc919154'
ROW72AUDIT='0a7c9826f2ac21a2551aea7f89325acbee072cea113be80aaf054a5a2dbf81b0'
ROWS=(72,73,75)
PIVOT=(F,'31111',0,0,'full')
BASE=11107
ENTRY=23727
CROSS_CAP_PROXY=15_000_000

MATCH=[('31111',0,3,0,1),('32111',0,0,0,0),('32111',0,1,0,1),
       ('32110',1,2,1,2),('32111',1,1,1,1)]
GAUGE=[(F,'31100',0,2,'full'),(T,'21111',0,1,'full'),
       (F,'31110',0,1,'full'),(F,'31111',0,1,'full'),(T,'21111',0,2,'full'),
       (T,'31110',0,3,'full'),(F,'31111',0,2,'full'),(T,'22210',0,2,'full')]
DIRECT=[(T,'22111',1,5),(S,'21111',1),(T,'22111',1,6),(T,'21111',0,3)]


def extend_basis(reads,rids):
    # Kernel of the known q72 row, using only entries known on every
    # requested output. Each nonzero divisor is recorded via its mod ratio.
    usable=[(i,d) for i,d in enumerate(reads) if all(str(j) in d['values'] for j in (72,*rids))]
    where=next((i for i,d in usable if d['values']['72']),None)
    out=[]
    for i,d in usable:
        if i==where:continue
        d72=d['values']['72']
        if d72:
            u=reads[where]['values']
            c=d72*pow(u['72'],-1,P)%P
            terms=[(i,1),(where,-c%P)]
        else:
            terms=[(i,1)]
        y=[sum(w*reads[j]['values'][str(r)] for j,w in terms)%P for r in rids]
        out.append(dict(terms=terms,projection=y))
    return out,where


def certificate(reads,rids):
    C,eliminator=extend_basis(reads,rids)
    H=[]
    picked=[]
    for d in C:
        v=d['projection']
        if Q.B.minor(np.asarray([*H,v],dtype=np.int64).T)['rank']>len(H):
            picked.append(d);H.append(v)
    if len(H)!=len(rids):
        return None
    H=np.asarray(H,dtype=np.int64).T
    lower=J.determinant(H,P)
    r=tuple([72,*rids])
    sign=(-1)**sum(j<74 for j in r)
    unit=BASE*ENTRY*lower*sign%P
    assert unit and lower
    return dict(eliminate72_candidate=eliminator,lower_rows=list(rids),selected=picked,
                lower_square=H.tolist(),lower_unit=lower,row_sort_sign=sign,natural_unit=unit,
                appended_unit=BASE*ENTRY*lower%P,known_pivot=ENTRY,
                common_rows=sorted([*range(72),74,*r]),
                unknown_pivot_crosses_unused=True)


def inputs_fixed():
    d=Q.DOC/'p05_full32_metric_d9_genuine_row72_first-20261203'
    paths=(d.with_name(d.name+'-ledger.json'),d.with_suffix('.json'))
    assert tuple(N.W.digest(p) for p in paths)==(ROW72,ROW72AUDIT)
    return tuple(map(A.load,paths))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    args=p.parse_args()
    assert not args.out.exists()
    tick=monotonic()
    sf,sa=old()
    _,b,m,_=load_fixed()
    rf,ra=inputs_fixed()
    assert sf['projected_pivot_cols']==[[0],[0],[57847],[0]] and sa['subset_unit']==BASE
    assert ra['unit']==55194 and rf['gains'][0]['read']==ENTRY
    assert tuple(rf['gains'][0]['id'])==PIVOT and rf['residual_unknown']
    assert 55194==-BASE*ENTRY%P
    G=np.asarray(m['carried_basis']['corrected_kernel_square'],dtype=np.int64)
    K=np.asarray(b['corrected_old_kernel_offblock'],dtype=np.int64)
    W0=np.column_stack((-(K@Q.T.inverse(G)%P),np.eye(4,dtype=np.int64)))%P
    assert W0.tolist()==sf['reduced_functionals']
    W={j:W0[j-72] for j in ROWS}
    assert not (W0@np.vstack((G,K))%P).any()
    words,_=inputs()
    rr={j:np.flatnonzero(w) for j,w in W.items()}
    raw={tuple(k):v for k,v in b['raw_cache']}
    ground,ip,M,_=N.top_system()
    top=[ground[i] for i in ip]
    idx={k:i for i,k in enumerate(ground)}
    zeros=np.zeros(42,dtype=np.int64)
    tau=lambda k:M[:,idx[k]] if len(k)<5 else zeros
    barred={tuple(x['id']) for s in (b,sf,rf) for x in s['attempts']}
    barred|=set(map(tuple,b['old_kernel_pivots']))|set(top)|{PIVOT}
    def cache(k,row):
        v=raw.get(k)
        i=rr[row]
        if v is not None and all(v[j] is not None for j in i):
            return [int(W[row][i]@np.asarray([v[j] for j in i],dtype=np.int64)%P)]
    missing=[j for j,k in enumerate(top) if any(cache(k,row) is None for row in ROWS)]
    ready=[]
    for lab,i,j,u,v in MATCH:
        k=(T,lab,i,j);l=(F,lab,u,v)
        if k not in idx or l not in idx or k in barred or l in barred:continue
        a=tau(k)[missing];bb=tau(l)[missing]
        ib=np.flatnonzero(bb)
        if not len(ib):continue
        h=int(ib[0]);rho=-int(a[h])*pow(int(bb[h]),-1,P)%P
        assert rho and not ((a+rho*bb)%P).any()
        ready.append(dict(form='matched direct',terms=[(k,1),(l,rho)],
                          missing_top_pivot_id=top[missing[h]],missing_top_pivot=int(bb[h])))
    gens=[dict(form='quadric',terms=[(k,1)]) for k in GAUGE if k not in barred]
    simple=[dict(form='cached-top direct',terms=[(k,1)]) for k in DIRECT if k not in barred]
    cand=ready[:2]+gens[:4]+ready[2:3]+simple[:2]+gens[4:6]+simple[2:]
    assert all(k not in barred for r in cand for k,x in r['terms'])
    dual={j:Dual([words[42+i] for i in rr[j]],w[None,rr[j]],lambda k,j=j:cache(k,j),check_left=False)
          for j,w in W.items()}
    out=dict(schema='p05-d9-triangular-73-75-v1',parent72=ROW72,audit72=ROW72AUDIT,chart=B.CHART,
             target_sha256=TARGET,prime=P,pre_pivot_unit=BASE,retained_natural_unit=55194,
             original_31111_id=PIVOT,original_31111_known_row72=ENTRY,original_31111_crosses='unknown and unused',
             row_functionals={j:w.tolist() for j,w in W.items()},
             retained_literal_cells=412,missing_top_indices=missing,old_ids_barred=sorted(barred),
             planned=cand,columns=[],events=[],certificates={},target_residual_not_inferred=True)
    memo={}
    def save():
        out.update(seconds=monotonic()-tick,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        u=args.out.with_suffix('.tmp');u.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        u.replace(args.out)
    def raw_read(k,row):
        tag=(k,row)
        if tag in memo:return memo[tag]
        d=dual[row]
        f,l,r,_=d.reader.high(*k[:2])
        mode=k[-1] if len(k)==5 else 'direct'
        pp,num=d.packet_data(k[0],mode,f)
        cost=cost_profile(pp,tuple(map(int,k[1])),1)
        if not cost['surviving_packets_per_row'][0]:
            raise ValueError(('no supported packet on this reduced function mod prime',k,row))
        if cost['weighted_exterior_entries'][0]>CROSS_CAP_PROXY:
            raise RuntimeError(('folded support preflight declined',cost['weighted_exterior_entries'][0]))
        print('raw',row,k,cost['weighted_exterior_entries'][0],flush=True)
        y,p=d.evaluate(k)
        assert len(y)==1 and not p['control_left'] and p['combined_band_moves']<=Q.CAP
        q=dict(id=k,row=row,raw=y[0],support=cost,proof=p)
        out['events'].append(q);memo[tag]=q;save()
        return q
    def one(gen,row):
        tt=gen['terms']
        tv=sum((a*tau(k) for k,a in tt),start=zeros.copy())%P
        assert not tv[missing].any()
        known=[dict(id=top[j],coefficient=int(tv[j]),value=cache(top[j],row)[0])
               for j in np.flatnonzero(tv)]
        entries=[raw_read(k,row) for k,_ in tt]
        v=(sum(t['raw']*q[1] for q,t in zip(tt,entries,strict=True))
           -sum(t['coefficient']*t['value'] for t in known))%P
        return v,dict(top_correction=known,raw_values=[x['raw'] for x in entries])
    save()
    for gen in cand:
        r=dict(**gen,values={},details={},blockers={},role='triangular candidate')
        out['columns'].append(r)
        for row in (73,75,72):
            # Avoid a row-72 contraction on a confirmed lower zero unless
            # it is needed as the first measured cancellation column.
            if row==72 and not any(r['values'].values()):
                if len(r['values'])<2 or any('72' in t['values'] for t in out['columns'][:-1]):
                    continue
            try:
                v,d=one(gen,row)
                r['values'][str(row)]=v
                r['details'][str(row)]=d
            except ERRORS as exc:
                r['blockers'][str(row)]=repr(exc)
            print('column',row,gen['terms'],r['values'].get(str(row)),r['blockers'].get(str(row)),flush=True)
            for ids1 in [(73,),(75,),(73,75)]:
                q=certificate(out['columns'],ids1)
                if q:
                    out['certificates'][','.join(map(str,ids1))]=q
            save()
            if '73,75' in out['certificates']:
                print('unit76',out['certificates']['73,75']['natural_unit'],flush=True)
                return
    out['bounded_queue_complete']=True
    out['no_ch_zero_upper_bound']=True
    save()


if __name__=='__main__':
    main()
