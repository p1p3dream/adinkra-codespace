#!/usr/bin/env python3
"""Recover only missing old-witness data on the frozen rows 80..83."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_final80_full31100 import (
    A,B,N,P,Q,F,Dual,ERRORS,Budget,build_masks,compress,fused,graph,inputs,literal_check,
    make_seeds,projection_form,right_reverse,fold)
from p05_full32_metric_d9_momentum_transpose_d2 import left_transpose
from p05_full32_metric_d9_schur_continuation import weighted_direct
from p05_full32_metric_d9_disjoint_panels import J,TARGET
from p05_full32_metric_d9_audit_panel80_blocker import CARRY,BLOCKED

PANEL='b70e3b4a6124f80cb3e640ae37da14e0233a6a0679d560836490df633b88143f'
CONTROL=(F,'31100',0,0,'full')
GROUP=(F,'31110',1)
SCALAR=('scalar','21111',0)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('--rows',type=int,nargs='+',default=[80,81,82,83])
    p.add_argument('--resume-kernel-checkpoint',type=Path)
    a=p.parse_args()
    assert not a.out.exists() and len(a.rows)==len(set(a.rows))
    assert all(80<=i<84 for i in a.rows)
    start=monotonic()
    carry=Q.DOC/'p05_full32_metric_d9_genuine_final80_direct-20261203-carry.json'
    panel=Q.DOC/'p05_full32_metric_d9_genuine_panel80_joint-20261203-ledger.json'
    assert (N.W.digest(carry),N.W.digest(panel))==(CARRY,PANEL)
    c=A.load(carry)['carried_basis']
    b=A.load(panel)
    assert b['parent']==CARRY and b['target_sha256']==TARGET and b['chart_sha256']==B.CHART
    assert J.determinant(np.array(c['corrected_kernel_square'],dtype=np.int64),P)*8949%P==27220
    raw={tuple(k):v[:] for k,v in b['raw_cache']}
    original={k:v[:] for k,v in raw.items()}
    old={tuple(k):v for k,v in c['raw_cache']}
    assert all(raw[k][:len(v)]==v for k,v in old.items())
    seen={}
    for t in b['literal_reads']:
        k=tuple(t['id'])
        for i,v in zip(t['rows'],t['values'],strict=True):
            assert (k,i) not in seen and raw[k][i-42]==v
            seen[k,i]=v
    assert len(seen)==128 and len(b['literal_reads'])==50
    piv=list(map(tuple,c['kernel_pivots']))
    tops=list(map(tuple,b['old_top_pivots']))
    cc=c['kernel_coefficients']
    beta=c['btop']
    assert len(piv)==38 and all(cc) and len(tops)==42 and sum(bool(j) for j in beta)==41
    missing=[BLOCKED]+[(*GROUP,j,'full') for j in range(4)]+[SCALAR]
    assert [k for k in piv if any(raw.get(k,[None]*42)[i-42] is None for i in range(80,84))]==missing
    assert [cc[piv.index(k)] for k in missing]==[40265,60505,54242,43700,24183,60842]
    assert all(raw[CONTROL][i-42] is not None for i in range(80,84))
    ids,ip,T,_=N.top_system()
    ix={k:j for j,k in enumerate(ids)}
    assert [ids[j] for j in ip]==tops
    top_correction=sum((w*T[:,ix[k]] for w,k in zip(cc,piv,strict=True) if len(k)<5),
                       start=np.zeros(42,dtype=np.int64))%P
    base=Q.DOC/'p05_full32_metric_d9_schur_56_block-20261203-ledger.json'
    seed=A.load(base)
    assert seed['old_top_coefficients']==((np.array(beta)+top_correction)%P).tolist()
    assert all(raw.get(k,[None]*42)[i-42] is None for k,w in zip(tops,beta,strict=True) if w for i in a.rows)
    word,y=inputs()
    out=dict(schema='p05-d9-panel80-missing-witness-v1',parent=PANEL,carry=CARRY,prime=P,
             unit80=27220,cap=Q.CAP,rows=a.rows,preserved_prior_cells=128,
             missing_kernel_ids=missing,missing_kernel_coefficients=[cc[piv.index(k)] for k in missing],
             raw_top_count=41,raw_top_coefficients=beta,top_subtraction_verified_once=True,
             target=y[80:84].tolist(),row_results={},new_kernel_cells=[],no_candidate_reads=True)
    def save():
        out.update(seconds=monotonic()-start,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        out['recovered_residuals']={k:v['residual'] for k,v in out['row_results'].items() if 'residual' in v}
        tmp=a.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
        tmp.replace(a.out)
    def put(k,i,v):
        t=raw.setdefault(k,[None]*42)
        assert t[i-42] is None
        t[i-42]=int(v)
        out['new_kernel_cells'].append(dict(id=k,row=i,value=int(v)))
    if a.resume_kernel_checkpoint:
        z=A.load(a.resume_kernel_checkpoint)
        assert z['parent']==PANEL and z['carry']==CARRY and z['rows']==a.rows
        assert len(z['new_kernel_cells'])==5 and not z['recovered_residuals']
        assert list(z['row_results'])==['80']
        row=z['row_results']['80']
        assert not row['top_scalar'] and not row['top_groups'] and 'direct_scalar_kernel' not in row
        assert row['kernel']['31100']['literal_same_axis_control']['reproduced']==original[CONTROL][38]
        out['row_results']=z['row_results']
        for b0 in z['new_kernel_cells']:
            k=tuple(b0['id'])
            assert k in missing[:5] and b0['row']==80
            assert row['kernel'][k[1]]['values'][str(k[3])]==b0['value']
            put(k,80,b0['value'])
        out['resumed_kernel_checkpoint']=N.W.digest(a.resume_kernel_checkpoint)
        out['earlier_seconds']=z['seconds']
    save()
    groups=defaultdict(list)
    for j,(k,w) in enumerate(zip(tops,beta,strict=True)):
        if w and k[0]!='scalar':groups[k[:2]].append((j,k,w))
    for i in a.rows:
        row=out['row_results'].setdefault(str(i),dict(target=int(y[i]),kernel={},top_scalar=[],top_groups=[]))
        save()
        lit=[word[i]]
        R=Dual(lit,np.ones((1,1),dtype=np.int64),lambda _:None,check_left=False).reader
        phase='init'
        try:
            f,*_=R.high(*BLOCKED[:2])
            pp0=fold(Q.packets(f,True,lit)+Q.packets(f,False,lit),[1],0)
            for lab,li,writes,norms in [('31100',0,[2],[6750,2658,46389]),
                                        ('31110',1,list(range(4)),[13051,37000,47986,50510])]:
                if all(raw.get((F,lab,li,j,'full'),[None]*42)[i-42] is not None for j in writes):
                    assert lab in row['kernel']
                    continue
                phase=('pruned kernel',lab,li)
                f,lo,hi,n=R.high(F,lab)
                k=dict(normalization=n,mask_progress={},fused_progress={})
                row['kernel'][lab]=k
                h=tuple(map(int,lab))
                z,src=compress(pp0,h,emit=True,nrows=1,work_cap=Q.CAP)
                meter=Budget(sum(z['arithmetic_work']))
                k.update(prep_moves=meter.used,packet_sha256=z['compressed_packet_digest'],
                         compressed_packets=len(src),weighted_exterior=z['multiplicity_weighted_entries_after'][0])
                pk=[(0,w,w,dict(p),dict(e[0]),()) for w,p,e in src]
                plan=Q.FactoredPlan(f,h,{x[2] for x in pk})
                rg=graph(plan,pk)
                try:
                    d,m,st=build_masks(f,plan,pk,rg,meter,k['mask_progress'])
                    k['mask']=st
                    vals,nodes=fused(f,plan,pk,lo[li],rg,d,m,meter,k['fused_progress'])
                    del d,m
                    l0=literal_check(f,plan,pk,lo[li],rg[0],vals,
                                     [j for j in nodes if plan.path[j][1]>=0],meter)
                    assert l0['compared_nonzero'] and l0['root_path']
                    k['literal_branch']=l0
                    co,st=make_seeds(f,plan,rg[0],vals,pk,Q.CAP-meter.used)
                    meter.meter('right_seed_assembly',st['moves'])
                    dual,rr=right_reverse(f,plan,co,meter)
                    k.update(right_seeds=st,right_transpose=rr,values={})
                    assert n['copy_normalization']['unit_norms']==norms
                    # 31100 copy 0 is the already committed same-axis control.
                    # Read it only in this shared vector, never commit it again.
                    for j in [0]+writes if lab=='31100' else writes:
                        u=hi[j]
                        wu=B.S.weyl(f,u)
                        meter.meter('native_norm_terms',len(wu))
                        assert projection_form(f,u,wu)==norms[j]
                        meter.meter('native_right_pairing',len(u))
                        x=sum(c*dual.get(t,0) for t,c in u.items())%P
                        k['values'][str(j)]=x*pow(norms[j],-1,P)%P
                    if lab=='31100':
                        oldval=original[CONTROL][i-42]
                        assert k['values']['0']==oldval
                        k['literal_same_axis_control']=dict(id=CONTROL,expected=oldval,reproduced=k['values']['0'])
                    for j in writes:
                        put((F,lab,li,j,'full'),i,k['values'][str(j)])
                finally:
                    k['moves']=meter.used
                    k['meter']=meter.note()
                    save()

            phase='direct scalar missing kernel and raw top'
            # One singleton metric packet stream. Reuse the right contractions
            # for both scalar left copies of a highest weight where applicable.
            sf,*_=R.high(*SCALAR[:2])
            pp=fold(N.E.packets(sf,lit),[1],0)
            orders=defaultdict(list)
            for k,w in [(SCALAR,cc[piv.index(SCALAR)])]+[(k,w) for k,w in zip(tops,beta,strict=True)
                                                         if w and k[0]=='scalar']:
                orders[k[1]].append((k,w))
            scalar_value=0
            for lab,items in orders.items():
                f,lo,hi,n=R.high('scalar',lab)
                H=tuple(map(int,lab))
                zz,sx=compress(pp,H,emit=True,nrows=1,work_cap=Q.CAP)
                pre=sum(zz['arithmetic_work'])
                pk=[(0,w,w,dict(q),dict(e[0]),()) for w,q,e in sx]
                plan=Q.FactoredPlan(f,H,{r[2] for r in pk})
                rights=defaultdict(list)
                for k,w in items:
                    li,rj=divmod(k[2],len(hi))
                    rights[rj].append((li,k,w))
                used=pre
                for j,items0 in rights.items():
                    rr,u=Q.scalar_right(f,plan,hi[j],pk,Q.CAP-used)
                    used+=u['moves']
                    za,v=left_transpose(f,plan,[lo[t] for t,_,_ in items0],pk,rr,Q.CAP-used)
                    used+=v['moves']
                    for (_,k,w),z0 in zip(items0,za,strict=True):
                        t=dict(id=k,weight=w,raw=z0,normalization=n,right=u,left=v,moves_in_block=used)
                        if k==SCALAR:
                            assert u['norm_inverse']==35259
                            put(k,i,z0)
                            row['direct_scalar_kernel']=t
                        else:
                            row['top_scalar'].append(t)
                            scalar_value+=w*z0
                    save()

            kt=[raw[k][i-42] for k in piv]
            assert all(q is not None for q in kt)
            row['raw_kernel_total']=sum(a*b for a,b in zip(cc,kt,strict=True))%P
            row['raw_top_scalar_total']=scalar_value%P
            save()
            phase='weighted raw top'
            bt=B.Batch(lit)
            non_scalar=0
            for (typ,lab),terms in groups.items():
                phase=('weighted raw top',typ,lab)
                def commit(record,done):
                    by={(t['type'],t['highest']):t for t in row['top_groups']}
                    if (typ,lab) not in by:
                        row['top_groups'].append(record)
                        by[typ,lab]=record
                    by[typ,lab]['factors']=done
                    save()
                fail=weighted_direct(bt,typ,lab,terms,[],commit)
                if fail:
                    row['blocker']=fail
                    break
                r=next(t for t in row['top_groups'] if (t['type'],t['highest'])==(typ,lab))
                assert len(r['factors'])==r['factor_rank']
                non_scalar+=sum(t['value'][0] for t in r['factors'])
            if 'blocker' not in row:
                assert len(row['top_scalar'])+sum(len(g['items']) for g in row['top_groups'])==41
                row['raw_top_weighted_total']=(scalar_value+non_scalar)%P
                old_witness=(row['raw_kernel_total']+row['raw_top_weighted_total'])%P
                row.update(old_witness=old_witness,residual=(int(y[i])-old_witness)%P,
                           target_substitution_checked=True)
            save()
        except ERRORS as exc:
            row['blocker']=dict(phase=phase,detail=repr(exc))
            save()
        finally:
            assert all(raw[k][j-42]==v for (k,j),v in seen.items())
        if 'blocker' in row:
            # Do not repeat the blocked axis or presume it is the same on
            # another row. Keep its durable completed pieces for the next brief.
            out['stopped_at_first_blocked_axis']=i
            save()
            break
    if len(out['recovered_residuals'])==len(a.rows):
        out['all_requested_residuals_recovered']=True
    save()


if __name__=='__main__':
    main()
