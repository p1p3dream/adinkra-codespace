#!/usr/bin/env python3
"""Probe unused exact top-kernel generators after the literal four-row carry."""
from argparse import ArgumentParser
from pathlib import Path
import gzip
import json
import resource
from time import monotonic

import numpy as np

from p05_full32_metric_d9_fold_61_62 import BiReader
from p05_full32_metric_d9_disjoint_panels import A,B,J,N,P,Q,TARGET
from p05_full32_metric_d9_panel64_recover_dual import SEED


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('panel','target','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    st=monotonic()
    assert N.W.digest(a.target)==TARGET and not a.out.exists()
    carry,t=map(A.load,(a.panel,a.target))
    assert carry['parent']==SEED and carry['target_sha256']==TARGET
    assert [carry['start'],carry['stop']]==[64,68] and not carry['panel_passed_by_unit']
    assert carry['blocker']['stage']=='bounded quotient screen exhausted'
    p0=carry['old_unit']
    assert p0==55197
    L=np.asarray(carry['old_row_elimination'],dtype=np.int64)
    W=np.column_stack((-L,np.eye(4,dtype=np.int64)))%P
    inds=np.flatnonzero(np.any(W,axis=0))
    raw={tuple(k):v for k,v in carry['raw_cache']}
    oldpiv=set(map(tuple,carry['old_kernel_pivots']))
    seen={tuple(r['id']) for r in carry['attempts']}
    gain=[r for r in carry['attempts'] if r.get('gains_minor')]
    oldrank=len(gain)
    yc=np.asarray(carry['residual_after_old_witness'],dtype=np.int64)
    cached={}
    def literal(k):
        if k in cached:
            return cached[k]
        v=raw.get(k)
        if v is not None and all(v[i] is not None for i in inds):
            return (W[:,inds]@np.asarray([v[i] for i in inds],dtype=np.int64)%P).tolist()
        return None
    ch=Q.DOC/'p05_full32_metric_d9_compact_full_chart-20261203-ledger.json.gz'
    assert N.W.digest(ch)==B.CHART
    coords=json.loads(gzip.decompress(ch.read_bytes()))['coordinate_rows']
    assert all(coords[i]==t['targets'][i]['coordinate'] for i in range(42,68))
    words=[tuple(z['word']) for z in coords[42:68]]
    rr=BiReader(words,W,literal)
    out=dict(schema='p05-panel64-fresh-folded-gains-v1',parent=N.W.digest(a.panel),
             target_sha256=TARGET,scope_rows=list(range(64,68)),literal_functionals=W.tolist(),
             word_labels=words,residual=yc.tolist(),old_unit=p0,old_rank_gain=oldrank,
             old_projected_pivots=[dict(id=r['id'],projected=r['projected']) for r in gain],
             attempts=[],literal_frozen_nonpivot_reads_replayed=False)
    def write():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        tmp=a.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        tmp.replace(a.out)
    todo=[
        ('symmetric_traceless','31110',0,1,'full'),('symmetric_traceless','31110',1,1,'full'),
        ('symmetric_traceless','31110',0,2,'full'),('symmetric_traceless','31110',1,2,'full'),
        ('symmetric_traceless','31111',0,0,'full'),('symmetric_traceless','31111',0,1,'full'),
        ('two_form','31100',0,1,'full'),('two_form','31100',0,2,'full'),
        ('symmetric_traceless','32100',0,0,'full'),('symmetric_traceless','32100',0,1,'full'),
        ('two_form','31110',0,0,'full'),('two_form','31110',1,0,'full'),
        ('scalar','22111',0,1,'radical'),('scalar','22111',1,1,'radical')]
    write()
    for key in todo:
        if key in seen or key in oldpiv:
            continue
        rec=dict(id=key)
        try:
            v,proof=rr.eval(key)
            cached[key]=v
            assert isinstance(v,list) and len(v)==4
            rec.update(projected=v,literal_read=proof)
            H=np.asarray([r['projected'] for r in gain]+[v],dtype=np.int64).T
            if Q.B.minor(H)['rank']>len(gain):
                rec['gains_minor']=True
                gain.append(rec)
        except (AssertionError,RuntimeError,ValueError,StopIteration,IndexError,KeyError) as exc:
            rec['blocker']=repr(exc)
        out['attempts'].append(rec)
        H=np.asarray([r['projected'] for r in gain],dtype=np.int64).reshape(-1,4).T
        out.update(pivot_ids=[r['id'] for r in gain],pivot_columns=H.tolist(),
                   tested_quotient_rank=len(gain),target_augmented_rank=Q.B.minor(np.column_stack((H,yc)))['rank'])
        if len(gain)==4:
            z=Q.T.inverse(H)@yc%P
            assert np.array_equal(H@z%P,yc)
            unit=J.determinant(H,P)
            out.update(panel_passed_by_unit=True,quotient_unit=unit,combined_unit=p0*unit%P,
                       correction_coefficients_mod_prime=z.tolist(),rows_certified=68)
            write()
            return
        print(rec['id'],rec.get('projected'),rec.get('blocker'),len(gain),flush=True)
        write()
    mm=Q.B.minor(H)
    rows=sorted(mm['rows'])
    unit=J.determinant(H[rows],P)*p0%P
    aug=np.column_stack((H,yc))
    d=[(64+i,J.determinant(aug[[*rows,i]],P)*p0%P) for i in range(4) if i not in rows]
    out.update(panel_passed_by_unit=False,certified_subset=[64+i for i in rows],
               certified_subset_unit=unit,augmented_scope_units=d,bounded_screen_exhausted=True)
    write()


if __name__=='__main__':
    main()
