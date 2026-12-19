#!/usr/bin/env python3
"""Bind the two nested folded minors to a literal 68-row carry if both pass."""
from argparse import ArgumentParser
from pathlib import Path
import gzip
import json
import resource
from time import monotonic

import numpy as np

from p05_full32_metric_d9_disjoint_panels import A,B,J,N,P,Q,TARGET,Panel
from p05_full32_metric_d9_fold_64_66 import SEAL,FOLDED,LITERAL,Y
from p05_full32_metric_d9_momentum_transpose_d2 import left_transpose

M64='d9bc41aaa734cf9faac75ec38c4f26c00a79ec1be6178f0376d546220b0bd13c'


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('materialized64','audit66','fold66','literal66','fold68','target','out'):
        p.add_argument(k,type=Path)
    p.add_argument('--resume-from',type=Path)
    p.add_argument('--dual-prefix',action='store_true')
    a=p.parse_args()
    st=monotonic()
    assert all(N.W.digest(f)==s for f,s in ((a.materialized64,M64),(a.audit66,SEAL),
                                            (a.fold66,FOLDED),(a.literal66,LITERAL),(a.target,TARGET)))
    assert not a.out.exists()
    m,o,f,l,h,t=map(A.load,(a.materialized64,a.audit66,a.fold66,a.literal66,a.fold68,a.target))
    assert h['parent']==SEAL and h['common_68_by_unit'] and h['old_unit']==48503
    assert h['residual']==Y.tolist()
    ids,ip,T,_=N.top_system()
    idx={k:j for j,k in enumerate(ids)}
    top=[ids[i] for i in ip]
    tau=lambda k:T[:,idx[k]] if len(k)<5 else np.zeros(42,dtype=np.int64)
    G0=np.array(m['carried_basis']['corrected_kernel_square'],dtype=np.int64)
    oldp=list(map(tuple,m['carried_basis']['kernel_pivots']))
    b0=np.asarray(m['carried_basis']['btop'],dtype=np.int64)
    c0=np.asarray(m['carried_basis']['kernel_coefficients'],dtype=np.int64)
    assert oldp==list(map(tuple,l['old_kernel_pivots'])) and J.determinant(G0,P)*8949%P==55197
    S=[42+i for i in range(22)]
    mid=[65,67]
    miss=[64,66]
    raw={tuple(k):{42+i:x for i,x in enumerate(v) if x is not None} for k,v in l['raw_cache']}
    ch=Q.DOC/'p05_full32_metric_d9_compact_full_chart-20261203-ledger.json.gz'
    assert N.W.digest(ch)==B.CHART
    co=json.loads(gzip.decompress(ch.read_bytes()))['coordinate_rows']
    assert all(t['targets'][j]['coordinate']==co[j] for j in range(42,68))
    words={j:tuple(co[j]['word']) for j in range(42,68)}
    out=dict(schema='p05-d9-materialized-68-v1',target_sha256=TARGET,chart_sha256=B.CHART,
             parent_fold68=N.W.digest(a.fold68),parent=SEAL,old_materialized64=M64,start=64,stop=68,
             reads=[],panel_passed_by_unit=False)
    if a.resume_from:
        old=A.load(a.resume_from)
        assert old['parent_fold68']==out['parent_fold68'] and not old['panel_passed_by_unit']
        out=old
        out['resumed_from']=N.W.digest(a.resume_from)
        if 'blocker' in out:
            out.setdefault('earlier_blockers',[]).append(out.pop('blocker'))
        for key,values in old['raw_snapshot']:
            raw[tuple(key)]={42+i:v for i,v in enumerate(values) if v is not None}
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                   raw_snapshot=[(k,[v.get(j) for j in range(42,68)]) for k,v in raw.items()])
        u=a.out.with_suffix('.tmp')
        u.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        u.replace(a.out)
    def cp(rec):
        out['reads'].append(rec)
        save()
    panel=Panel(words,42,68,raw,cp)
    panel.limit_words=8
    save()
    def read_prefix(k,full):
        if not a.dual_prefix or len(k)!=5 or k[0]!='symmetric_traceless' or k[4]!='full':
            return panel.read_indices(k,full)
        vals=raw.setdefault(k,{})
        needed=[j for j in full if j not in vals]
        kind,lab,li,rj,mode=k
        for start in range(0,len(needed),6):
            group=needed[start:start+6]
            rr=__import__('p05_full32_metric_d9_quotient_56').Reader([words[j] for j in group])
            f,le,ri,norm=rr.high(kind,lab)
            pp,pl,_=rr.data(kind,lab,mode,f)
            nn=norm['copy_normalization']
            C0=np.asarray(nn['change_matrix'],dtype=np.int64)
            diag=np.diag(np.asarray(nn['original_highest_copy_gram'],dtype=np.int64))
            want=[li]
            for j0 in range(len(le)):
                if j0!=li and all(row in raw.get((kind,lab,j0,rj,mode),{}) for row in group):
                    want.append(j0)
                    break
            if rj and not all(row in raw.get((kind,lab,li,k0,mode),{}) for row in group for k0 in range(rj)):
                # This branch genuinely needs an unmodified raw right
                # copy; do not assume unknown lower responses are zero.
                from p05_full32_metric_d9_schur_continuation import mix
                v=mix(ri,Q.T.inverse(C0)[rj])
                norm0=int(diag[rj])
                orth=False
            else:
                if rj and len(want)>1 and not all(
                    row in raw.get((kind,lab,want[1],k0,mode),{}) for row in group for k0 in range(rj)):
                    want=want[:1]
                v=ri[rj]
                norm0=nn['unit_pivots'][rj]
                orth=bool(rj)
            rhs,rg=B.S.full_right(f,pl,v,pp,Q.CAP)
            assert pow(norm0,-1,P)==rg['norm_inverse']
            for pos,row in enumerate(group):
                sub={j:{i:x for i,x in d.items() if pp[i][0]==pos} for j,d in rhs.items()}
                vv,ll=left_transpose(f,pl,[le[i] for i in want],pp,{k:x for k,x in sub.items() if x},Q.CAP-rg['moves'])
                restored=[]
                low=[]
                for ell,x in zip(want,vv,strict=True):
                    if orth:
                        lower=[raw[kind,lab,ell,i,mode][row] for i in range(rj)]
                        c=int(C0[rj,:rj]@(diag[:rj]*lower%P))
                        x=(norm0*x-c)*pow(int(diag[rj]),-1,P)%P
                        low.append(lower)
                    restored.append(x)
                if len(restored)==2:
                    assert restored[1]==raw[kind,lab,want[1],rj,mode][row]
                vals[row]=restored[0]
                cp(dict(id=k,rows=[row],values=[restored[0]],proof=dict(
                   route='literal prefix dual with shared right',group=group,shared_right=rg,
                   transpose=ll,highest_normalization=norm,orthogonal=orth,raw_norm=int(diag[rj]),
                   transformed_left=want,orthogonal_or_raw_values=vv,prior_raw=low,
                   checked_control=restored[1:])))
        return np.array([vals[j] for j in full],dtype=np.int64)
    stage=None
    try:
        D0=np.asarray(l['corrected_old_kernel_offblock'],dtype=np.int64)
        L=np.asarray(l['old_row_elimination'],dtype=np.int64)
        Ginv=Q.T.inverse(G0)
        assert np.array_equal(D0@Ginv%P,L)
        k1=[tuple(v['id']) for v in o['candidates']]
        H0=np.asarray([v['read'] for v in o['candidates']],dtype=np.int64).T
        assert tuple(k1[0])==('scalar','22100',0,0,'active')
        E0=[]
        for i,k in enumerate(k1):
            stage=('old-66 folded column prefix',k)
            e=read_prefix(k,S)
            rawtail=(H0[:,i]+L@e)%P
            old=raw[k]
            for j,v in zip(range(64,68),rawtail.tolist(),strict=True):
                if j in old:assert old[j]==v
                old[j]=v
            E0.append(e.tolist())
        E=np.asarray(E0,dtype=np.int64).T
        F=(H0+L@E)%P
        G1=np.block([[G0,E],[D0[[1,3]],F[[1,3]]]])
        assert J.determinant(G1,P)*8949%P==48503
        v1=np.asarray(o['correction_weights_mod_prime'],dtype=np.int64)
        e1=Ginv@E%P@v1%P
        c1=np.r_[(c0-e1)%P,v1]
        b1=(b0+sum((int(v)*tau(k) for v,k in zip(e1,oldp,strict=True)),start=np.zeros(42,dtype=np.int64)))%P
        oldp+=k1
        S1=[*S,*mid]
        W=np.asarray(h['literal_functionals'],dtype=np.int64)
        assert W.shape==(2,26) and np.array_equal(W[:,[64-42,66-42]],np.eye(2,dtype=np.int64))
        inds=np.asarray(S1,dtype=np.int64)-42
        def restore(k,folded):
            nonlocal stage
            stage=('final-68 literal prefix',k)
            v=read_prefix(k,S1)
            tail=(np.asarray(folded,dtype=np.int64)-W[:,inds]@v)%P
            cache=raw[k]
            for j,z in zip(miss,tail.tolist(),strict=True):
                if j in cache:assert cache[j]==z
                cache[j]=z
            val=np.array([cache[j] for j in range(42,68)],dtype=np.int64)
            assert np.array_equal(W@val%P,folded)
            return val
        R0=np.block([[G0,E],[D0,F]])
        assert not (W@R0%P).any()
        k2=list(map(tuple,h['pivot_ids']))
        s0={tuple(r['id']):r for r in h['attempts'] if 'projected' in r}
        C0=[]
        for k in k2:
            rec=s0[k]
            vr=restore(k,rec['raw_folded'])
            for r in rec['top_support']:
                k0=tuple(r['id'])
                vr=(vr-int(r['coefficient'])*restore(k0,r['folded']))%P
            assert (W@vr%P).tolist()==rec['projected']
            C0.append(vr.tolist())
        C=np.asarray(C0,dtype=np.int64).T
        H2=W@C%P
        assert H2.tolist()==h['pivot_columns']
        M=np.column_stack((R0,C))
        d=np.asarray(h['correction_coefficients_mod_prime'],dtype=np.int64)
        # Inserting 64 and 66 into the natural order of the old
        # 66 rows moves them by a total of three transpositions.
        appended=[*inds,*[j-42 for j in miss]]
        s=J.determinant(M,P)*8949%P
        u=J.determinant(M[appended],P)*8949%P
        assert u==h['joint_unit'] and (s+u)%P==0
        d1=Q.T.inverse(G1)@C[inds]%P@d%P
        c=np.r_[(c1-d1)%P,d]
        b=(b1+sum((int(v)*tau(k) for v,k in zip(d1,oldp,strict=True)),start=np.zeros(42,dtype=np.int64))
              -sum((int(v)*tau(k) for v,k in zip(d,k2,strict=True)),start=np.zeros(42,dtype=np.int64)))%P
        assert np.array_equal(H2@d%P,Y)
        assert np.array_equal(M[inds]@np.r_[-d1,d]%P,np.zeros(len(S1),dtype=np.int64))
        out.update(panel_passed_by_unit=True,cumulative_passed=68,unit=s,
                   appended_order_unit=u,natural_order_sign=-1,
                   carried_basis=dict(unit=s,btop=b.tolist(),kernel_coefficients=c.tolist(),
                       corrected_kernel_square=M.tolist(),kernel_pivots=[*oldp,*k2],
                       raw_cache=[(k,[v.get(j) for j in range(42,68)]) for k,v in raw.items()]))
    except (AssertionError,RuntimeError,StopIteration,KeyError,IndexError) as exc:
        out['blocker']=dict(stage=stage,detail=repr(exc))
    save()


if __name__=='__main__':
    main()
