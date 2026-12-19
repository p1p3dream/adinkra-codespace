#!/usr/bin/env python3
"""Authenticate canonical finished rows and certify the exact restricted Gaussian ranks."""
import argparse
import hashlib
import json
from pathlib import Path
import struct
import subprocess
import tempfile

import numpy as np

from audit_canonical_primal_p3_publication import artifact,PRIMES,ROW_COUNT_2,ROW_COUNT_3
from export_primal_p2_rank_rows import collect,PROFILE,load


def gmul(a,b,p):
    x,y=map(int,a);u,v=map(int,b)
    return (x*u-y*v)%p,(x*v+y*u)%p


def ginv(a,p):
    x,y=map(int,a)
    d=pow((x*x+y*y)%p,-1,p)
    return x*d%p,-y*d%p


def rowminor(B, expected_columns, p):
    a=[[tuple(map(int,z)) for z in q] for q in B]
    k,n=len(a),B.shape[1]
    labels=[];det=(1,0)
    for j in range(n):
        if len(labels)==k:break
        col=len(labels)
        candidates=[r for r in range(col,k) if a[r][j]!=(0,0)]
        if not candidates:continue
        q=candidates[0]
        if q!=col:
            a[q],a[col]=a[col],a[q];det=gmul(det,(p-1,0),p)
        v=a[col][j]
        det=gmul(det,v,p)
        e=ginv(v,p)
        a[col]=[gmul(e,z,p) for z in a[col]]
        for i in range(k):
            if i==col:continue
            d=a[i][j]
            if d!=(0,0):
                updates=[gmul(d,x,p) for x in a[col]]
                a[i]=[((v1-x)%p,(v2-y)%p) for (v1,v2),(x,y) in zip(a[i],updates,strict=True)]
        labels.append(j)
    assert labels==expected_columns and len(labels)==k and det!=(0,0)
    f=[]
    for i in range(n):
        if i in labels:continue
        q=[(0,0)]*n;q[i]=(1,0)
        for j,row in zip(labels,a,strict=True):
            q[j]=tuple(-x%p for x in row[i])
        f.append(q)
    return det,f


def check_all(X,K,p):
    for vector in K:
        for k in range(0,len(X),8192):
            a=X[k:k+8192].astype(np.int64)
            u=np.zeros(len(a),dtype=np.int64);v=u.copy()
            for j,(x,y) in enumerate(vector):
                if x==0 and y==0:continue
                q,r=a[:,j,0],a[:,j,1]
                u=(u+q*x-r*y)%p
                v=(v+q*y+r*x)%p
            assert not (u.any() or v.any())
    return len(K)*len(X)


def verify_rank(X,p,ordinals,bin_path,tmp):
    cols=len(ordinals)
    assert X.shape==(len(X),cols,2) and X.dtype==np.dtype('<u4')
    out=tmp/'current-matrix.bin'
    with out.open('wb') as f:
        f.write(struct.pack(f'<3I{cols}I',p,len(X),cols,*ordinals))
        X.tofile(f)
    with out.open('rb') as f:digest=hashlib.file_digest(f,'sha256').hexdigest()
    tool=subprocess.run([str(bin_path),str(out)],text=True,capture_output=True,check=True)
    raw=[list(map(int,z.split())) for z in tool.stdout.splitlines()]
    assert raw[0][:3]==[p,len(X),cols] and raw[0][3]==len(raw)-1
    pivot_ids=[ordinals.index(c) for c,_ in raw[1:]]
    pivot_rows=[i for _,i in raw[1:]]
    assert all(0<=r<len(X) for r in pivot_rows) and len(set(pivot_rows))==len(pivot_rows)
    det,basis=rowminor(X[pivot_rows],pivot_ids,p)
    tested=check_all(X,basis,p)
    return {'row_count':len(X),'column_count':cols,'exact_finite_field_rank':len(pivot_ids),
            'matrix_sha256':digest,'pivot_ordinals':[ordinals[i] for i in pivot_ids],'pivot_row_ids':pivot_rows,
            'independent_pivot_minor_value':det,'right_kernel_columns':basis,
            'independent_full_row_kernel_residuals':tested,'gpu_log':tool.stderr.strip()}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('root',type=Path);ap.add_argument('gpu_binary',type=Path)
    ap.add_argument('--end-group',type=int)
    a=ap.parse_args()
    gpu_binary=a.gpu_binary.resolve(strict=True)
    folder=a.root/'probe-output'
    manifest=load(folder/'p3-production-manifest.json')
    assert manifest['row_schema_version']==PROFILE
    if a.end_group is not None:
        assert 0<=a.end_group<manifest['groups']
    groups=[]
    evidence=[]
    for path in sorted((folder/'jobs').glob('p3-g*-mp012/status.json')):
        status=load(path)
        if status['state']!='succeeded':continue
        group=status['result'][0]['job']['group_index']
        if a.end_group is not None and group>a.end_group:continue
        check=load(path.with_name('checkpoint.json'))
        if check['state']!='artifact_published':continue
        assert len(status['result'])==3 and len(check['primes'])==3
        assert [v['prime'] for v in status['result']]==list(PRIMES)
        assert group==check['group_index']
        arts=[artifact(q,r,folder,r['prime']) for r in status['result'] for q in r['artifacts']]
        groups.append((check,status['result']))
        evidence.append({'group':group,'manifest_sha256':check['manifest_sha256'],
                         'checkpoint_bundle_sha256':check['bundle_sha256'],
                         'cubic_artifacts':arts})
    completed=sorted(q['group'] for q in evidence)
    assert len(completed)==len(set(completed))
    cutoff=max(completed) if a.end_group is None else a.end_group
    assert completed==list(range(cutoff+1)), f'missing canonical groups through {cutoff}: {completed}'
    assert all(q['manifest_sha256']==manifest['manifest_sha256'] for q in evidence)
    expected_ordinals={
        p:sorted(i for q in manifest['jobs'] if q['prime']==p and q['group_index']<=cutoff
                 for i in q['global_ordinals'])
        for p in PRIMES
    }
    assert all(ids==list(range(len(ids))) for ids in expected_ordinals.values())
    if cutoff+1==manifest['groups']:
        assert all(len(ids)==77 for ids in expected_ordinals.values())
    answers={}
    with tempfile.TemporaryDirectory(prefix='fk-canonical-prefix-rank-') as temp:
        for p in PRIMES:
            leading=collect(manifest,groups,p)
            ids=sorted(leading)
            lookup={q['ordinal']:q for e in evidence for q in e['cubic_artifacts'] if q['prime']==p}
            assert ids and ids==sorted(lookup)==expected_ordinals[p]
            def read(q):
                blob=(folder/q['relative_path']).read_bytes()
                assert hashlib.sha256(blob).hexdigest()==q['artifact_sha256']
                return np.frombuffer(blob,offset=156,dtype='<u4').reshape(ROW_COUNT_3,2)
            P2=np.stack([np.frombuffer(leading[i],dtype='<u4').reshape(ROW_COUNT_2,2) for i in ids],axis=1)
            P3=np.stack([read(lookup[i]) for i in ids],axis=1)
            J=np.concatenate((P2,P3),axis=0)
            reports={k:verify_rank(X,p,ids,gpu_binary,Path(temp)) for k,X in (
                        ('leading',P2),('cubic_inner_only',P3),('joined_not_full_cubic',J))}
            answers[str(p)]={'ordinals':ids,'rank_checks':reports}
    out={'schema':'11d-canonical-primal-published-prefix-ranks-v1','production_manifest_sha256':manifest['manifest_sha256'],
         'completed_groups':completed,'completed_evidence':evidence,'results':answers,
         'scope':'Read-only authenticated complete publications only. No unpublished columns, no missing outer-contraction terms, and no replacement for the literal ordinary physical F or K quotient.'}
    print(json.dumps(out,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
