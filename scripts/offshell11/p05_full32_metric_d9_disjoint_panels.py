#!/usr/bin/env python3
"""Carry genuine joint lifts on frozen compact rows in restartable disjoint panels."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from time import monotonic
import gzip
import json
import resource

import numpy as np

import p05_full32_metric_d9_quotient_56 as R
from p05_full32_metric_d9_momentum_transpose_d2 import left_transpose
from p05_full32_metric_d9_schur_continuation import weighted_direct

A,B,J,N,P,Q=R.A,R.B,R.J,R.N,R.P,R.Q
SEAL='a36cf59085d3e9765ebeab6701f6e0f6788efa9457d4c91b0705fa8e825b32b2'
LEDGER='87af525475a483bb84137e2abd08d2ea4498d2e8f7c55a16d3e8e13eb9b27c31'
TARGET='b8082b5afe81725d839f4de8a4841756ebf24d915d6f83d658546c4481538094'


def maps(parent,p56,l56):
    assert N.W.digest(parent)==R.CH and N.W.digest(p56)==SEAL and N.W.digest(l56)==LEDGER
    src,cert,ledger=map(A.load,(parent,p56,l56))
    U=np.asarray(cert['raw_b'],dtype=np.int64)
    pivots=list(map(tuple,ledger['old_gauge_pivots']))
    raw={k:U[:,j].tolist() for j,k in enumerate(pivots)}
    tmap={tuple(k['id']):k for k in ledger['attempts'] if 'projected' in k}
    for k in ledger['raw_direct_cache']:
        raw[tuple(k['id'])]=k['values']
    for key,t in tmap.items():
        raw[key]=t['values']
    C=[U[:,j].tolist() for j in range(U.shape[1])]
    for pivot in cert['selected_pivots']:
        key=tuple(pivot['id'])
        pivots.append(key)
        r=tmap[key]
        C.append(r.get('top_subtracted_values',r['values']))
    G=np.asarray(C,dtype=np.int64).T
    assert J.determinant(G,P)*8949%P==cert['selected_unit']==28016
    v=cert['continuation_coefficients_mod_prime']
    c=np.array(v['raw_gauge_coefficients']+v['appended_coefficients'],dtype=np.int64)
    b=np.array(v['raw_top_coefficients'],dtype=np.int64)
    bg=np.asarray(src['old_top_coefficients'],dtype=np.int64)
    seed=dict(btop=b.tolist(),kernel_coefficients=c.tolist(),corrected_kernel_square=G.tolist(),
              kernel_pivots=pivots,unit=28016,raw_cache=[(k,v) for k,v in raw.items()])
    assert len(pivots)==14
    return seed,bg,tmap


class Panel:
    def __init__(self,allwords,start,stop,raw,checkpoint):
        self.allwords=allwords
        self.start=start
        self.stop=stop
        self.raw=raw
        self.readers={}
        self.dual_right={}
        self.cp=checkpoint
        self.limit_words=24

    def read(self,key,begin,end):
        return self.read_indices(key,list(range(begin,end)))

    def read_indices(self,key,indices):
        # Store per-column literal reads, not cursor-dependent projected
        # columns. Old and new row intervals can then be extended without
        # repeating a cell, even after that column becomes a pivot.
        v=self.raw.setdefault(key,{})
        assert len(set(indices))==len(indices)
        missing=[j for j in indices if j not in v]
        while missing:
            use=tuple(missing[:self.limit_words])
            if key[0]=='explicit':
                vals=[A.residue(x) for x in J.promoted_column([self.allwords[j] for j in use])]
                proof=dict(explicit=True)
            elif (self.start>=68 and all(j>=self.start for j in use) and len(key)==5
                  and key[0]=='symmetric_traceless' and key[1] in ('31110','31111') and key[4]=='full'):
                # Same missing-left route as the four-row 31110 recovery.
                # Keep the original per-transaction cap. In particular do
                # not charge another right descent for a second left copy.
                typ,lab,li,rj,mode=key
                if use not in self.readers:
                    self.readers[use]=R.Reader([self.allwords[j] for j in use])
                rr=self.readers[use]
                f,le,ri,norm=rr.high(typ,lab)
                pp,pl,_=rr.data(typ,lab,mode,f)
                props=norm['copy_normalization']
                T=np.asarray(props['change_matrix'],dtype=np.int64)
                diag=np.diag(np.asarray(props['original_highest_copy_gram'],dtype=np.int64))
                orth=(rj>0 and all(j in self.raw.get((typ,lab,li,k,mode),{})
                                     for j in use for k in range(rj)))
                nk=(*key[:2],rj,mode,use,orth)
                if nk not in self.dual_right:
                    if orth:
                        basis=ri[rj]
                        nu=props['unit_pivots'][rj]
                    else:
                        from p05_full32_metric_d9_schur_continuation import mix
                        basis=mix(ri,Q.T.inverse(T)[rj])
                        nu=int(diag[rj])
                    rhs,rs=B.S.full_right(f,pl,basis,pp,Q.CAP)
                    assert pow(int(nu),-1,P)==rs['norm_inverse']
                    self.dual_right[nk]=(rhs,rs,nu)
                    extra=rs['moves']
                else:extra=0
                rhs,rs,nu=self.dual_right[nk]
                for k,j in enumerate(use):
                    sub={n:{i:v for i,v in d.items() if pp[i][0]==k} for n,d in rhs.items()}
                    y,s=left_transpose(f,pl,[le[li]],pp,{n:d for n,d in sub.items() if d},Q.CAP-rs['moves'])
                    rawvals=[]
                    q=y[0]
                    if orth:
                        rawvals=[self.raw[typ,lab,li,i,mode][j] for i in range(rj)]
                        q=(int(nu)*q-int(T[rj,:rj]@(diag[:rj]*rawvals%P)))*pow(int(diag[rj]),-1,P)%P
                    v[j]=q
                    self.cp(dict(id=key,rows=[j],values=[q],proof=dict(
                        route='disjoint panel dual with shared right',normalization=norm,orthogonal=orth,
                        raw_norm=int(diag[rj]),orthogonal_norm=int(nu),lower_raw_values=rawvals,unrestored=y[0],
                        right=rs,transpose=s,counted_right_moves=extra,
                        total_block_moves=rs['moves']+s['moves'])))
                    extra=0
                missing=missing[len(use):]
                continue
            elif (len(key)==5 and key[0]=='symmetric_traceless' and key[4]=='full'
                  and key[1] in ('22200','31100','31110','31111','32100') and key[3]>0
                  and all(t in self.raw.get((*key[:3],k,'full'),{})
                          for t in use for k in range(key[3]))):
                # Descend just the new orthogonal copy; restore the raw
                # response using the previous committed raw copies.
                rr=R.Reader([self.allwords[j] for j in use])
                typ,lab,li,rj,mode=key
                f,le,ri,norm=rr.high(typ,lab)
                pp,plan,_=rr.data(typ,lab,mode,f)
                ng=norm['copy_normalization']
                inverse=Q.T.inverse(np.asarray(ng['change_matrix'],dtype=np.int64))
                A0=np.asarray(ng['change_matrix'],dtype=np.int64)
                assert inverse[rj,rj]==1 and not inverse[rj,rj+1:].any()
                norms=ng['unit_pivots']
                raw_norm=np.diag(np.asarray(ng['original_highest_copy_gram'],dtype=np.int64))
                lower=np.array([[self.raw[(*key[:3],k,'full')][t] for t in use]
                               for k in range(rj)],dtype=np.int64)
                rhs,rg=B.S.full_right(f,plan,ri[rj],pp,Q.CAP)
                part,lg=B.C.compact_columns(f,plan,le[li],pp,[rhs],len(use),Q.CAP-rg['moves'])
                # Orthogonal_j = raw_j + sum A[j,k] raw_k.
                vals=((norms[rj]*np.asarray(part[0],dtype=np.int64)
                      - A0[rj,:rj]@(raw_norm[:rj,None]*lower%P))
                      *pow(int(raw_norm[rj]),-1,P)%P).tolist()
                proof=dict(route='orthogonal-copy carry with committed lower raw copies',
                           right=rg,left=lg,orthogonal_value=part[0],lower_raw_values=lower.tolist(),
                           normalization=norm,total_block_moves=rg['moves']+lg['moves'])
            else:
                if use not in self.readers:
                    self.readers[use]=R.Reader([self.allwords[j] for j in use])
                vals,proof=self.readers[use].evaluate(key)
                vals=vals.tolist()
            v.update(zip(use,vals,strict=True))
            self.cp(dict(id=key,rows=use,values=vals,proof=proof))
            missing=missing[len(use):]
        return np.array([v[j] for j in indices],dtype=np.int64)


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('parent','certificate56','ledger56','target','out'):
        p.add_argument(k,type=Path)
    p.add_argument('--previous',type=Path)
    p.add_argument('--resume-from',type=Path)
    p.add_argument('--width',type=int,default=4)
    p.add_argument('--park',type=Path,action='append',default=[],
                   help='Exclude cap-stopped IDs from each saved ledger before queuing.')
    a=p.parse_args()
    st=monotonic()
    assert N.W.digest(a.target)==TARGET and 1<=a.width<=8 and not a.out.exists()
    seed,bg,tmap=maps(a.parent,a.certificate56,a.ledger56)
    ground,ix,Tc,_=N.top_system()
    idx={k:j for j,k in enumerate(ground)}
    tops=[ground[j] for j in ix]
    target=A.load(a.target)
    coord=Q.DOC/'p05_full32_metric_d9_compact_full_chart-20261203-ledger.json.gz'
    assert N.W.digest(coord)==B.CHART
    cc=json.loads(gzip.decompress(coord.read_bytes()))
    assert all(x['coordinate']==r for x,r in zip(target['targets'],cc['coordinate_rows'],strict=True))
    y=np.array([t['raw_source_mod_prime'] for t in target['targets']],dtype=np.int64)
    words={j:tuple(v['word']) for j,v in enumerate(cc['coordinate_rows']) if v['kind']=='quotient'}
    start=56
    parent_sha=SEAL
    parked=set()
    for path in a.park:
        failed=A.load(path)
        assert failed['target_sha256']==TARGET and failed['chart_sha256']==B.CHART
        parked.update(tuple(r['id']) for r in failed['attempts'] if 'blocker' in r)
    if a.previous:
        previous=A.load(a.previous)
        if previous['schema']=='p05-genuine-fixed-disjoint-panels-audit-v1':
            assert previous['base']==SEAL and previous['exact_target_sha256']==TARGET
            tail=previous['panels'][-1]
            seed=tail['compatible_prefix_carry']
            start=previous['cumulative_passed_rows']
            assert tail['passed_through']==start-1 and seed['unit']==previous['common_unit']
        else:
            assert previous['panel_passed_by_unit'] and previous['target_sha256']==TARGET
            seed=previous['carried_basis']
            start=previous['stop']
        parent_sha=N.W.digest(a.previous)
    stop=min(start+a.width,104)
    assert 56<=start<stop<=104
    n=stop-start
    G=np.asarray(seed['corrected_kernel_square'],dtype=np.int64)
    piv=[tuple(k) for k in seed['kernel_pivots']]
    assert G.shape==(start-42,start-42)==(len(piv),len(piv))
    inv=Q.T.inverse(G)
    assert J.determinant(G,P)*8949%P==seed['unit']
    tau=lambda k: Tc[:,idx[k]] if len(k)<5 else np.zeros(42,dtype=np.int64)
    b=np.array(seed['btop'],dtype=np.int64)
    c=np.array(seed['kernel_coefficients'],dtype=np.int64)
    assert np.array_equal((b+sum((x*tau(k) for k,x in zip(piv,c,strict=True)),start=np.zeros(42,dtype=np.int64)))%P,bg)
    raw={}
    for k,v in seed['raw_cache']:
        raw[tuple(k)]={42+j:x for j,x in enumerate(v) if x is not None}
    out=dict(schema='p05-genuine-fixed-coordinate-disjoint-panel-v1',parent=parent_sha,
             target_sha256=TARGET,chart_sha256=B.CHART,prime=P,start=start,stop=stop,
             old_unit=seed['unit'],old_top_pivots=tops,old_kernel_pivots=piv,weighted_groups=[],
             literal_reads=[],attempts=[],panel_passed_by_unit=False)
    if a.park:
        out['parked_input_digests']=[N.W.digest(p) for p in a.park]
        out['parked_candidate_ids']=sorted(parked)
    def encode_cache():
        return [(k,[v.get(j) for j in range(42,stop)]) for k,v in raw.items()]
    if a.resume_from:
        prior=A.load(a.resume_from)
        assert all(prior[t]==out[t] for t in ('parent','start','stop','target_sha256','chart_sha256'))
        assert not prior['panel_passed_by_unit']
        out=prior
        out['resumed_checkpoint']=N.W.digest(a.resume_from)
        if 'blocker' in out:
            out.setdefault('earlier_measured_blockers',[]).append(out.pop('blocker'))
        for k,v in out['raw_cache']:
            raw[tuple(k)]={42+j:x for j,x in enumerate(v) if x is not None}
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                   raw_cache=encode_cache())
        tmp=a.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        tmp.replace(a.out)
    def cp(t):
        out['literal_reads'].append(t)
        save()
    pnl=Panel(words,start,stop,raw,cp)
    def rd(k,begin=start,end=stop):
        return pnl.read(k,begin,end)
    def corrected(k,begin=start,end=stop):
        ans=rd(k,begin,end)
        for i in np.flatnonzero(tau(k)):
            ans=(ans-int(tau(k)[i])*rd(tops[i],begin,end))%P
        return ans
    errors=(AssertionError,RuntimeError,StopIteration,ValueError,KeyError,IndexError)
    stage='initial'
    try:
        new=np.zeros(n,dtype=np.int64)
        # The currently chosen raw solution is one weighted vector;
        # literal gauge responses are also needed for later projection.
        for k,x in zip(piv,c,strict=True):
            if x:
                stage=('current kernel pivot',k)
                new=(new+int(x)*rd(k))%P
        for j,(k,x) in enumerate(zip(tops,b,strict=True)):
            if x and k[0]=='scalar':
                stage=('current scalar top component',k)
                new=(new+int(x)*rd(k))%P
        groups=defaultdict(list)
        for j,(k,x) in enumerate(zip(tops,b,strict=True)):
            if x and k[0]!='scalar':
                groups[k[:2]].append((j,k,int(x)))
        bat=B.Batch([words[j] for j in range(start,stop)])
        meter={(g['type'],g['highest']):g for g in out['weighted_groups']}
        for (typ,name),items in groups.items():
            stage=('current weighted tensor highest',typ,name)
            prev=meter.get((typ,name))
            def commit(rec,done):
                if (typ,name) not in meter:
                    meter[typ,name]=rec
                    out['weighted_groups'].append(rec)
                meter[typ,name]['factors']=done
                save()
            fail=weighted_direct(bat,typ,name,items,[] if prev is None else prev['factors'],commit)
            if fail:
                out['blocker']=fail
                save()
                return
            rec=meter[typ,name]
            part=sum(np.asarray(q['value'],dtype=np.int64) for q in rec['factors'])%P
            new=(new+part)%P
        residual=(y[start:stop]-new)%P
        out.update(panel_target=y[start:stop].tolist(),old_witness_values=new.tolist(),
                   residual_after_old_witness=residual.tolist())
        save()
        print('panel',start,stop,'residual',residual.tolist(),flush=True)
        K0=[]
        for k in piv:
            stage=('corrected kernel pivot on new panel',k)
            K0.append(corrected(k))
        K=np.asarray(K0,dtype=np.int64).T
        L=K@inv%P
        out.update(corrected_old_kernel_offblock=K.tolist(),old_row_elimination=L.tolist())
        save()
    except errors as ex:
        out['blocker']=dict(stage=stage,detail=repr(ex))
        save()
        print(out['blocker'],flush=True)
        return
    trials=out['attempts']
    done={tuple(t['id']) for t in trials}
    gain=[]
    for rec in trials:
        if rec.get('gains_minor'):
            gain.append(rec)
    occupancy={tuple(x['id']):x for x in trials}
    def record(key):
        if key in piv or key in done or key in parked:
            return
        rec=dict(id=key)
        try:
            b0=corrected(key,42,start)
            b1o=corrected(key,start,stop)
            z=(b1o-L@b0)%P
            rec.update(corrected_prefix=b0.tolist(),corrected_new=b1o.tolist(),projected=z.tolist(),
                       top_correction=tau(key).tolist(),raw_mode=('exact q0 kernel' if len(key)==5 else 'direct exact Schur correction'))
            C=np.array([v['projected'] for v in gain]+[rec['projected']],dtype=np.int64).T
            rank=Q.B.minor(C)['rank']
            if rank>len(gain):
                rec['gains_minor']=True
                gain.append(rec)
        except errors as ex:
            rec['blocker']=repr(ex)
        trials.append(rec)
        done.add(key)
        save()
        print('candidate',key,rec.get('projected'),rec.get('blocker'),'rank',len(gain),flush=True)

    cheap={'21111':0,'22100':1,'22200':2,'31100':3,'22111':4,'22210':5,
           '22211':6,'22220':7,'22222':8,'31110':9,'31111':10,'32100':11}
    j_pool=[j for j,k in enumerate(ground) if j not in ix and k not in piv
            and np.count_nonzero(Tc[:,j])<=1 and (k[1] in cheap or k in raw)]
    j_pool.sort(key=lambda j:(ground[j] not in raw,ground[j][0]!='symmetric_traceless',
                             cheap.get(ground[j][1],12),bool(Tc[:,j].any()),j))
    g0=[k for k in tmap if len(k)==5 and k not in piv and k[0]=='scalar']
    g1=[k for k in tmap if len(k)==5 and k not in piv and k[0]!='scalar']
    g2=[('symmetric_traceless','22200',0,0,'full'),('symmetric_traceless','22111',0,4,'full'),
        ('symmetric_traceless','22111',1,4,'full'),('symmetric_traceless','31100',0,1,'full'),
        ('symmetric_traceless','31110',0,0,'full'),('two_form','31100',0,0,'full')]
    candidates=[*g0,*[ground[j] for j in j_pool[:20]],*g1,
                *[ground[j] for j in j_pool[20:40]],*g2]
    for k in candidates:
        if len(gain)==n:
            break
        record(k)
    H=np.array([r['projected'] for r in gain],dtype=np.int64).reshape(-1,n).T
    aj=Q.B.minor(np.column_stack((H,residual)))['rank']
    out.update(gain_rank_mod_prime=len(gain),target_augmented_rank_mod_prime=aj)
    if len(gain)==n:
        s=J.determinant(H,P)
        assert s
        x=Q.T.inverse(H)@residual%P
        E0=np.array([r['corrected_prefix'] for r in gain],dtype=np.int64).T
        F0=np.array([r['corrected_new'] for r in gain],dtype=np.int64).T
        unit=seed['unit']*s%P
        J0=np.block([[G,E0],[K,F0]])
        assert J.determinant(J0,P)*8949%P==unit
        c1=(c-inv@E0%P@x)%P
        kernels=piv+[tuple(r['id']) for r in gain]
        cfull=np.concatenate((c1,x))
        t1=(bg-sum((d*tau(k) for k,d in zip(kernels,cfull,strict=True)),start=np.zeros(42,dtype=np.int64)))%P
        # Independent full substitution on every row of the new panel.
        y1=np.zeros(n,dtype=np.int64)
        for i,k in enumerate(tops):
            if t1[i]!=b[i]:
                y1=(y1+(int(t1[i])-int(b[i]))*rd(k))%P
        for k,x0,x1 in zip(piv,c,c1,strict=True):
            if x0!=x1:
                y1=(y1+(int(x1)-int(x0))*rd(k))%P
        for key,weight in zip(kernels[len(piv):],x,strict=True):
            y1=(y1+int(weight)*rd(key))%P
        assert np.array_equal((new+y1)%P,y[start:stop]) and np.array_equal(H@x%P,residual)
        out.update(panel_passed_by_unit=True,cumulative_passed=stop,panel_unit=s,combined_unit=unit,
                   gain_ids=kernels[len(piv):],projected_pivot_square=H.tolist(),
                   panel_coefficients_mod_prime=x.tolist(),all_new_rows_substituted=True,
                   carried_basis=dict(btop=t1.tolist(),kernel_coefficients=cfull.tolist(),
                       corrected_kernel_square=J0.tolist(),kernel_pivots=kernels,unit=unit,
                       raw_cache=encode_cache()))
    else:
        out.update(cumulative_passed=start,
                   blocker=dict(stage='bounded quotient screen exhausted',rank=len(gain),
                                columns=len(trials),augmented_rank=aj,
                                no_global_exclusion=True))
    save()
    print('end',start,stop,'rank',len(gain),'unit',out.get('combined_unit'),flush=True)


if __name__=='__main__':
    main()
