#!/usr/bin/env python3
"""Complete the literal carry of the two certified folded 64-row pivots."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import gzip
import json
import resource

import numpy as np

from p05_full32_metric_d9_disjoint_panels import A, B, J, N, P, Q, TARGET, Panel
from p05_full32_metric_d9_fold_61_62 import SEAL, PANEL

UNIT64='232b1fbe70667416de140fbccf6ed418fe9909e46f59e6e1a2db03a4e109cd2d'
FOLD='fcff3b1eae8c27296826c723958d4d41683656ded280b1a131d291d34da4eeb6'


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('carry62','panel62','audit64','fold64','target','out'):
        p.add_argument(k,type=Path)
    p.add_argument('--resume-from',type=Path)
    a=p.parse_args()
    st=monotonic()
    for f,h in ((a.carry62,SEAL),(a.panel62,PANEL),(a.audit64,UNIT64),(a.fold64,FOLD),(a.target,TARGET)):
        assert N.W.digest(f)==h
    assert not a.out.exists()
    carry,pa,a0,fd,tg=map(A.load,(a.carry62,a.panel62,a.audit64,a.fold64,a.target))
    assert a0['ledger']==FOLD and a0['common_64_unit']==55197
    s=carry['panels'][-1]
    rows=s['subset_row_ids']
    assert rows==[*range(61),63] and s['subset_unit']==36376
    u0=rows[42:]
    inds=np.array(u0)-42
    y0=[61,62]
    G=np.asarray(s['subset_corrected_kernel_square'],dtype=np.int64)
    k0=list(map(tuple,s['subset_kernel_pivots']))
    raw={tuple(k):{42+i:x for i,x in enumerate(v) if x is not None} for k,v in pa['raw_cache']}
    coord=Q.DOC/'p05_full32_metric_d9_compact_full_chart-20261203-ledger.json.gz'
    assert N.W.digest(coord)==B.CHART
    chart=json.loads(gzip.decompress(coord.read_bytes()))['coordinate_rows']
    assert all(a['coordinate']==z for a,z in zip(tg['targets'],chart,strict=True))
    words={j:tuple(r['word']) for j,r in enumerate(chart) if j>=42}
    W=np.asarray(a0['literal_functionals'],dtype=np.int64)
    assert np.array_equal(W[:,[61-42,62-42]],np.eye(2,dtype=np.int64))
    assert W.shape==(2,22)
    out=dict(schema='p05-d9-materialized-genuine-64-v1',target_sha256=TARGET,chart_sha256=B.CHART,
             before=SEAL,folded_certificate=UNIT64,folded_ledger=FOLD,start=62,stop=64,
             pivot_64_rows=list(range(64)),new_prefix_reads=[],panel_passed_by_unit=False)
    if a.resume_from:
        old=A.load(a.resume_from)
        assert old['folded_certificate']==UNIT64 and not old['panel_passed_by_unit']
        out=old
        out['resumed_from']=N.W.digest(a.resume_from)
        for key,v in out['raw_snapshot']:
            raw[tuple(key)]={42+i:x for i,x in enumerate(v) if x is not None}
        if 'blocker' in out:
            out.setdefault('earlier_blockers',[]).append(out.pop('blocker'))
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                   raw_snapshot=[(k,[v.get(j) for j in range(42,64)]) for k,v in raw.items()])
        tmp=a.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        tmp.replace(a.out)
    def cp(entry):
        out['new_prefix_reads'].append(entry)
        save()
    save()
    pn=Panel(words,42,64,raw,cp)
    pn.limit_words=10
    k1=list(map(tuple,fd['pivots']))
    E0,F0=[],[]
    for key,h in zip(k1,np.asarray(fd['pivot_columns'],dtype=np.int64).T,strict=True):
        try:
            pn.read_indices(key,u0)
        except (AssertionError,RuntimeError,KeyError,StopIteration,IndexError) as ex:
            out['blocker']=dict(id=key,missing_rows=[j for j in u0 if j not in raw.get(key,{})],
                                route='remaining disjoint literal prefix reads; use cached lower raw copies where possible',
                                detail=repr(ex))
            save()
            return
        v=raw[key]
        x=np.array([v[j] for j in u0],dtype=np.int64)
        z=(h-W[:,inds]@x)%P
        for j,n in zip(y0,z.tolist(),strict=True):
            if j in v:
                assert v[j]==n
            v[j]=n
        assert np.array_equal(W@np.array([v[j] for j in range(42,64)])%P,h)
        E0.append(x.tolist())
        F0.append(z.tolist())
    ids,ip,Tc,_=N.top_system()
    top=[ids[i] for i in ip]
    tau=lambda k:Tc[:,ids.index(k)] if len(k)<5 else np.zeros(42,dtype=np.int64)
    L=[]
    for k in k0:
        v=np.array([raw[k][j] for j in y0],dtype=np.int64)
        for i in np.flatnonzero(tau(k)):
            v=(v-int(tau(k)[i])*np.array([raw[top[i]][j] for j in y0],dtype=np.int64))%P
        L.append(v.tolist())
    K=np.array(L,dtype=np.int64).T
    E=np.array(E0,dtype=np.int64).T
    F=np.array(F0,dtype=np.int64).T
    T=Q.T.inverse(G)
    H=(F-K@T%P@E)%P
    assert H.tolist()==fd['pivot_columns'] and J.determinant(H,P)==41334
    R0=np.block([[G,E],[K,F]])
    natural=np.argsort([*u0,*y0])
    M=R0[natural]
    assert J.determinant(M,P)*8949%P==55197
    x=np.asarray(fd['correction_weights_mod_prime'],dtype=np.int64)
    r=np.array([38327,34410],dtype=np.int64)
    assert np.array_equal(H@x%P,r)
    d=T@E%P@x%P
    c0=np.asarray(s['subset_kernel_coefficients_mod_prime'],dtype=np.int64)
    c=np.r_[(c0-d)%P,x]
    b0=np.asarray(s['subset_raw_top_coefficients_mod_prime'],dtype=np.int64)
    b=(b0+sum((int(n)*tau(k) for n,k in zip(d,k0,strict=True)),start=np.zeros(42,dtype=np.int64)))%P
    assert np.array_equal(R0@np.r_[-d,x]%P,np.r_[np.zeros(len(k0),dtype=np.int64),r])
    out.update(panel_passed_by_unit=True,cumulative_passed=64,unit=55197,
               recovered_tail=dict(ids=k1,rows=y0,values=F.tolist(),folded=H.tolist()),
               carried_basis=dict(unit=55197,btop=b.tolist(),kernel_coefficients=c.tolist(),
                                  corrected_kernel_square=M.tolist(),kernel_pivots=[*k0,*k1],
                                  raw_cache=[(k,[v.get(j) for j in range(42,64)]) for k,v in raw.items()]),
               no_source_or_top_replay=True)
    save()
    print('materialized 64',out['seconds'],out['rss_bytes'],flush=True)


if __name__=='__main__':
    main()
