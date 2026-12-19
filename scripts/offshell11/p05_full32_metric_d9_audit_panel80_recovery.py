#!/usr/bin/env python3
"""Audit the missing-only panel checkpoint and the complete old-witness residual."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
import json

import numpy as np

from p05_full32_metric_d9_recover_panel80 import (
    A,N,P,Q,PANEL,CARRY,CONTROL,BLOCKED,GROUP,SCALAR,inputs,TARGET)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('recovery',type=Path)
    args=ap.parse_args()
    path=Q.DOC
    original=path/'p05_full32_metric_d9_genuine_panel80_joint-20261203-ledger.json'
    carry=path/'p05_full32_metric_d9_genuine_final80_direct-20261203-carry.json'
    assert (N.W.digest(original),N.W.digest(carry))==(PANEL,CARRY)
    b,c,r=map(A.load,(original,carry,args.recovery))
    assert (r['parent'],r['carry'],r['prime'],r['unit80'])==(PANEL,CARRY,P,27220)
    assert b['target_sha256']==c['target_sha256']==TARGET
    assert r['no_candidate_reads'] and not b['attempts']
    q=c['carried_basis']
    piv=list(map(tuple,q['kernel_pivots']))
    top=list(map(tuple,b['old_top_pivots']))
    w=np.asarray(q['kernel_coefficients'],dtype=np.int64)
    v=np.asarray(q['btop'],dtype=np.int64)
    assert v.tolist()==r['raw_top_coefficients']
    ids,ip,tau,_=N.top_system()
    assert [ids[j] for j in ip]==top
    iy={k:i for i,k in enumerate(ids)}
    tch=lambda k:tau[:,iy[k]] if len(k)<5 else np.zeros(42,dtype=np.int64)
    top_untouched=(v+np.array([tch(k) for k in piv],dtype=np.int64).T@w)%P
    seal=path/'p05_full32_metric_d9_schur_56_block-20261203-ledger.json'
    assert top_untouched.tolist()==A.load(seal)['old_top_coefficients']
    old={tuple(k):a for k,a in b['raw_cache']}
    raw={k:z[:] for k,z in old.items()}
    new={}
    for d in r['new_kernel_cells']:
        k=tuple(d['id'])
        j=d['row']
        assert k in piv and 80<=j<=83 and (k,j) not in new
        assert old.get(k,[None]*42)[j-42] is None
        val=d['value']
        new[k,j]=val
        raw.setdefault(k,[None]*42)[j-42]=val
    assert sum(len(x['rows']) for x in b['literal_reads'])==r['preserved_prior_cells']==128
    groups=defaultdict(dict)
    for j,(k,g) in enumerate(zip(top,v,strict=True)):
        if g and k[0]!='scalar':
            groups[k[:2]][k[2:]]=(j,int(g))
    _,target=inputs()
    done={}
    audit={}
    residual=[]
    combined_top_reads={}
    for sk,a in r['row_results'].items():
        i=int(sk)
        assert a['target']==int(target[i])
        km=a['kernel']
        row_norms={}
        for weight,l,ks in [('31100',0,[BLOCKED]),('31110',1,[(*GROUP,j,'full') for j in range(4)])]:
            if weight not in km or 'values' not in km[weight]:continue
            f=km[weight]
            assert f['prep_moves']+sum(f['meter'].values())==f['moves']<=Q.CAP
            assert f['literal_branch']['root_path'] and f['literal_branch']['compared_nonzero']
            assert f['right_transpose']['sampled_literal_right_coefficients']>0
            for k in ks:
                assert f['values'][str(k[3])]==new[k,i]
            row_norms[weight]=f['moves']
        if '31100' in km and 'literal_same_axis_control' in km['31100']:
            ctl=km['31100']['literal_same_axis_control']
            assert tuple(ctl['id'])==CONTROL
            assert ctl['expected']==ctl['reproduced']==old[CONTROL][i-42]
        pos=a.get('direct_scalar_kernel')
        if pos:
            assert tuple(pos['id'])==SCALAR and pos['raw']==new[SCALAR,i]
            assert 3042*pos['right']['norm_inverse']%P==1
        sc={}
        for g in a['top_scalar']:
            k=tuple(g['id'])
            assert k not in sc and k[0]=='scalar' and g['moves_in_block']<=Q.CAP
            assert v[top.index(k)]==g['weight']
            sc[k]=g['raw']
            combined_top_reads[k,i]=g['raw']
        sf=sum(int(v[top.index(k)])*t for k,t in sc.items())%P
        gt=set()
        tf=0
        for g in a['top_groups']:
            k=g['type'],g['highest']
            assert k not in gt and k in groups
            gt.add(k)
            fac=g['factors']
            assert sum(t['moves'] for t in fac)<=Q.CAP
            items={tuple(key[2:]):(j,a0) for j,key,a0 in g['items']}
            assert items==groups[k]
            dimR=len(g['original_norms'])
            dimL=len(fac[0]['A'])
            expected=np.zeros((dimL,dimR),dtype=np.int64)
            for j,jw in items.items():
                expected[j]=jw[1]
            if len(fac)==g['factor_rank']:
                U=sum((np.outer(t['A'],t['B']) for t in fac),start=np.zeros_like(expected))%P
                assert np.array_equal(U,expected)
                tf+=sum(t['value'][0] for t in fac)
            else:
                assert 'blocker' in a and list(a['blocker'].values())
        audit[sk]=dict(literal_control=km.get('31100',{}).get('literal_same_axis_control'),
                       kernel_moves=row_norms,top_scalar_count=len(sc),top_group_count=len(gt),
                       blocker=a.get('blocker'))
        if 'residual' in a:
            assert gt==groups.keys() and len(sc)+sum(len(groups[g]) for g in gt)==41
            assert sf==a['raw_top_scalar_total']
            kv=np.array([raw[k][i-42] for k in piv],dtype=np.int64)
            s=int(w@kv%P)
            t=(sf+tf)%P
            assert (s,t)==(a['raw_kernel_total'],a['raw_top_weighted_total'])
            y0=(s+t)%P
            z=(int(target[i])-y0)%P
            assert y0==a['old_witness'] and z==a['residual'] and (y0+z)%P==int(target[i])
            done[sk]=z
            audit[sk].update(kernel_total=s,raw_top_total=t,old_witness=y0,target=int(target[i]),residual=z)
    assert r['recovered_residuals']==done
    need={i for k in piv for i in np.flatnonzero(tch(k))}
    # Top ranks here are only requirements for a later literal corrected
    # elimination. The weighted top subtotal does not supply their cells.
    missing=[(top[j],i) for j in sorted(need) for i in range(80,84)
             if (top[j],i) not in combined_top_reads and old.get(top[j],[None]*42)[i-42] is None]
    out=dict(schema='p05-d9-panel80-missing-recovery-audit-v1',recovery=N.W.digest(args.recovery),
             parent=PANEL,carry=CARRY,prime=P,retained_unit80=27220,
             preserved_literal_cells=128,new_kernel_cells=len(new),row_audits=audit,
             residuals=done,full_residual_available=len(done)==4,
             new_panel_extension=False,no_candidates_started=True,
             next_elimination_missing_top_ids=sorted({k for k,_ in missing}),
             next_elimination_missing_top_cells=len(missing),
             raw_top_terms_counted_once=True,resumed_kernel_checkpoint=r.get('resumed_kernel_checkpoint'))
    if len(done)==4:
        out['natural_rows_80_to_83_residual']=[done[str(i)] for i in range(80,84)]
        if not missing:
            K=np.array([[raw[k][i-42] for k in piv] for i in range(80,84)],dtype=np.int64)
            for j in sorted(need):
                vals=[combined_top_reads.get((top[j],i),old.get(top[j],[None]*42)[i-42]) for i in range(80,84)]
                assert all(t is not None for t in vals)
                K=(K-np.outer(vals,[tch(k)[j] for k in piv]))%P
            G=np.array(q['corrected_kernel_square'],dtype=np.int64)
            L=K@Q.T.inverse(G)%P
            assert np.array_equal(L@G%P,K)
            out.update(corrected_old_kernel_offblock=K.tolist(),old_row_elimination=L.tolist(),
                       old_pivot_elimination_verified=True,elimination_uses_individual_top_ids=[top[j] for j in sorted(need)])
    print(json.dumps(out,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
