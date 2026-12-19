#!/usr/bin/env python3
"""Single-row-first extension of the fixed 0..71,74 exact square."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_fold_64_66 import Dual
from p05_full32_metric_d9_fold_70 import A,B,J,N,P,Q,TARGET,ERRORS,inputs
from p05_full32_metric_d9_fold_72_75 import load_fixed,cost_profile,T,F,S

OLD_LEDGER='6a02e69d601be9d7afc49b4f784cac5e6e6223053a4d194544a15b2c52cb7c13'
OLD_AUDIT='ca2dbab8fa55e21200a42cf74654b1d19e840b49bd944d46714b8153b2bc28ad'
ROWS=(72,73,75)
RHO=11107
BUDGET={72:8,73:5,75:4}
# Cheap direct checks first on the dense fallback rows. Row 72 leads with
# the specifically requested unread two-form 31111 copies.
G72=[(F,'31111',0,j,'full') for j in (0,1,2)]
G72 += [(F,'31100',0,2,'full'),(F,'31110',0,1,'full'),(T,'31111',0,1,'full'),
        (T,'31110',0,3,'full'),(T,'21111',0,1,'full'),(T,'22210',0,2,'full'),
        (T,'21111',0,2,'full'),(F,'31110',1,1,'full'),(T,'31111',0,4,'full')]
D=[(S,'21111',1),(T,'22111',1,5),(T,'22111',0,5),(T,'21111',0,3),
   (T,'21111',0,5),(T,'22000',0,0),(T,'22000',0,1),(T,'22111',1,6),(T,'21111',0,7)]
G73=[(F,'31111',0,3,'full'),(F,'31100',0,2,'full'),(T,'21111',0,4,'full'),
     (F,'31110',0,2,'full'),(T,'31111',0,5,'full')]
G75=[(F,'31111',0,4,'full'),(F,'31110',1,2,'full'),(T,'21111',0,5,'full'),
     (T,'31111',0,3,'full'),(F,'32100',0,1,'full')]
ALL={72:G72+D,73:G73+D+G72,75:G75+D+G73}


def old():
    d=Q.DOC/'p05_full32_metric_d9_genuine_folded_panel72_support-20261203'
    l=d.with_name(d.name+'-ledger.json');a=d.with_suffix('.json')
    assert (N.W.digest(l),N.W.digest(a))==(OLD_LEDGER,OLD_AUDIT)
    return A.load(l),A.load(a)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    st=monotonic()
    fold,carry=old()
    panel,b,m,au=load_fixed()
    assert carry['rows_with_common_exact_fit']==[*range(72),74]
    assert carry['subset_unit']==RHO and carry['selected_ids']==[[S,'22000',0]]
    assert fold['projected_pivot_cols']==[[0],[0],[57847],[0]]
    M=np.asarray(m['carried_basis']['corrected_kernel_square'],dtype=np.int64)
    K=np.asarray(b['corrected_old_kernel_offblock'],dtype=np.int64)
    W0=np.column_stack((-(K@Q.T.inverse(M)%P),np.eye(4,dtype=np.int64)))%P
    assert W0.tolist()==fold['reduced_functionals']
    assert not (W0@np.vstack((M,K))%P).any()
    W={j:W0[j-72].copy() for j in ROWS}
    target=dict(zip(ROWS,(61550,64740,61154),strict=True))
    proven=[*range(72),74]
    archives={tuple(k):v for k,v in b['raw_cache']}
    def rd(w,k):
        v=archives.get(k)
        use=np.flatnonzero(w)
        if v is not None and all(v[i] is not None for i in use):
            return [int(w[use]@np.asarray([v[i] for i in use],dtype=np.int64)%P)]
        return None
    ctl=fold['cached_control']
    assert carry['cached_norm_inverse']==ctl['norm_inverse']==22560
    assert [rd(w,tuple(ctl['id']))[0] for w in W0]==carry['cached_raw_control']==[0,0,45910,0]
    barred=set(tuple(x['id']) for s in (b,fold) for x in s['attempts'])
    barred.update(map(tuple,b['old_kernel_pivots']))
    barred.update(map(tuple,carry['selected_ids']))
    ids,ip,Tc,_=N.top_system()
    top=[ids[i] for i in ip]
    idx={k:i for i,k in enumerate(ids)}
    tau=lambda k:Tc[:,idx[k]] if len(k)<5 else np.zeros(42,dtype=np.int64)
    barred.update(top)
    words,_=inputs()
    readers={}
    def reader(w):
        key=tuple(map(int,w))
        if key not in readers:
            use=np.flatnonzero(w)
            readers[key]=Dual([words[j+42] for j in use],w[None,use],lambda k:rd(w,k),check_left=False)
        return readers[key]
    out=dict(schema='p05-d9-folded-row72-first-v1',panel=OLD_AUDIT,folded_panel=OLD_LEDGER,
             chart=B.CHART,target_sha256=TARGET,start_unit=RHO,prime=P,initial_rows=proven.copy(),
             bare_functionals={j:w.tolist() for j,w in W.items()},initial_residual=target.copy(),
             isolated72_support=int(np.count_nonzero(W[72])),prior_ids_excluded=sorted(barred),
             cached_control_without_replay=dict(id=ctl['id'],four_values=ctl['raw_folded'],
                                                 right_norm_inverse=ctl['norm_inverse']),
             queue_profiles=[],attempts=[],gains=[],cross_reads=[],no_source_or_top_replay=True)
    def save():
        out.update(unit=unit,common_rows=sorted(proven),row_order=proven,seconds=monotonic()-st,
                   rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                   open_functionals={r:w.tolist() for r,w in W.items()},residual_unknown=frozen,
                   live_residual=target.copy())
        q=a.out.with_suffix('.tmp')
        q.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        q.replace(a.out)
    def eligible(k,row,w):
        d=reader(w)
        f,le,ri,props=d.reader.high(*k[:2])
        i,j=(k[2],k[3]) if len(k)>3 else divmod(k[2],len(ri))
        assert i<len(le) and j<len(ri)
        mode=k[-1] if len(k)==5 else 'direct'
        avail=[top[j] for j in np.flatnonzero(tau(k)) if rd(w,top[j]) is None]
        if avail:
            raise KeyError(('missing archived top cross read',tuple(avail)))
        pp,old=d.packet_data(k[0],mode,f)
        z=cost_profile(pp,tuple(map(int,k[1])),1)
        return dict(packets=z['surviving_packets_per_row'][0],weights=z['surviving_weights'],
                    raw_packet_count=old,weighted_exterior=z['weighted_exterior_entries'][0],
                    weighted_polynomial=z['weighted_polynomial_entries'][0],
                    highest_nnz=[len(le[i]),len(ri[j])],highest_receipts=props)
    def read(k,r,w):
        v,p=reader(w).evaluate(k)
        assert len(v)==1 and len(p['dual'])==1 and p['combined_band_moves']<=Q.CAP
        sub=[dict(id=top[j],weight=int(tau(k)[j]),folded=rd(w,top[j])[0]) for j in np.flatnonzero(tau(k))]
        w0=(v[0]-sum(j['weight']*j['folded'] for j in sub))%P
        return dict(id=k,row=r,functional=w.tolist(),raw=v[0],corrected=w0,top_correction=sub,proof=p)
    unit=RHO
    frozen=False
    save()
    live=set(ROWS)
    consumed=set()
    used={r:0 for r in ROWS}
    for row in ROWS:
        if row not in live:
            continue
        w=W[row]
        # List eligible IDs without performing any contraction. Print the
        # first live weight/read so a long-running right descent is visible.
        for k in ALL[row]:
            if k in barred or k in consumed or used[row]>=BUDGET[row]:
                continue
            er=dict(id=k,row=row)
            try:
                meta=eligible(k,row,w)
                er.update(meta)
            except ERRORS as ex:
                er['preflight_blocker']=repr(ex)
            out['queue_profiles'].append(er)
            save()
            if not er.get('packets'):
                continue
            # Decline the largest packet supports before spending a full
            # arithmetic cap, except the requested first row 72 test.
            if row!=72 and er['weighted_exterior']>14_000_000:
                er['not_queued']='folded support proxy above voluntary preflight bound'
                save()
                continue
            lab,mode=k[1],k[-1] if len(k)==5 else 'direct'
            if (k[0],lab,mode) in reader(w).stopped:
                er['not_queued']='previous stop in this identical row-function band'
                save()
                continue
            consumed.add(k)
            used[row]+=1
            print('read',row,k,'support',er['weighted_exterior'],flush=True)
            try:
                z=read(k,row,w)
            except ERRORS as e:
                z=dict(id=k,row=row,blocker=repr(e))
            out['attempts'].append(z)
            save()
            print(row,k,z.get('corrected'),z.get('blocker'),flush=True)
            v=z.get('corrected',0)
            if not v:
                continue
            swaps=sum(j>row for j in proven)
            perm=[*proven,row]
            # Maintain the determinant in natural row order. The stored
            # pivot-row order may not itself be natural.
            natural_sign=(-1)**swaps
            before=unit
            unit=natural_sign*unit*v%P
            coeff=target[row]*pow(v,-1,P)%P
            proven=perm
            rec=dict(row=row,id=k,read=v,old_unit=before,natural_sign=natural_sign,
                     unit=unit,modular_correction=coeff,pre_elimination_target=target[row])
            out['gains'].append(rec)
            save()
            print('unit',unit,'new row',row,flush=True)
            live.remove(row)
            target.pop(row)
            W.pop(row)
            # Only needed cross reads of this new actual pivot are allowed.
            # In a cross cap we retain the unit but do not pretend to know
            # the new projected residual or do later unrelated reads.
            for rr in sorted(live):
                try:
                    u=read(k,rr,W[rr])
                except ERRORS as exc:
                    u=dict(id=k,row=rr,blocker=repr(exc))
                out['cross_reads'].append(u)
                save()
                print('cross',rr,u.get('corrected'),u.get('blocker'),flush=True)
                if 'blocker' in u:
                    frozen=True
                    save()
                    return
                cross=u['corrected']
                W[rr]=(W[rr]-cross*pow(v,-1,P)*w)%P
                target[rr]=(target[rr]-cross*coeff)%P
            save()
            break
    out['bounded_queue_complete']=True
    out['unscheduled_or_unread_ids']=sorted(set().union(*map(set,ALL.values()))-barred-consumed)
    out['no_characteristic_zero_ceiling']=True
    save()


if __name__=='__main__':
    main()
