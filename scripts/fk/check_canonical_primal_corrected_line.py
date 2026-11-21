#!/usr/bin/env python3
"""Replay the known actual-geometric descent line in the canonical diagnostic."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from audit_canonical_primal_covariant_merge import compare_ref,read_refs
from audit_canonical_primal_p3_publication import audit,PRIMES,ROW_COUNT_2,ROW_COUNT_3
from export_primal_p2_rank_rows import collect,load


LINE={1:8,2:-4,15:-1,16:1,17:1,18:-1}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ('legacy','corrected','references'):
        ap.add_argument(name,type=Path)
    z=ap.parse_args()
    refs=read_refs(z.references)
    def base(x):return x/'probe-output'
    manifest=base(z.legacy)/'p3-production-manifest.json'
    raw=manifest.read_bytes()
    assert raw==(base(z.corrected)/manifest.name).read_bytes()
    groups=[]; cubic={}; evidence={}
    for g,c in ((1,1),(2,2),(10,15),(11,16),(12,17),(13,18)):
        x=z.legacy if c<15 else z.corrected
        opts={} if c<15 else {'expected_words':refs[g][0]['next_word']}
        k=audit(x,g,[c],**opts)
        ref=compare_ref(k,refs[g]) if c>=15 else None
        ck=load(base(x)/'jobs'/f'p3-g{g}-mp012'/'checkpoint.json')
        groups.append((ck,k['terminal']['result']))
        evidence[c]={'group':g,'source_hash':k['terminal']['result'][0]['source_terms_sha256'][0],
                     'B5_reference':ref,'checkpoint_sha256':k['checkpoint_file_sha256']}
        for col in k['independent_cubic_artifact_records']:
            f=base(x)/col['relative_path']
            b=f.read_bytes()
            assert sha256(b).hexdigest()==col['artifact_sha256']
            cubic[col['prime'],c]=np.frombuffer(b,offset=156,dtype='<u4').reshape(ROW_COUNT_3,2)
    fields={}
    for p in PRIMES:
        lead=collect(json.loads(raw),groups,p)
        assert set(lead)==set(LINE)
        a=np.zeros((ROW_COUNT_2,2),dtype=np.int64)
        b=np.zeros((ROW_COUNT_3,2),dtype=np.int64)
        for c,r in LINE.items():
            a+=r*np.frombuffer(lead[c],dtype='<u4').reshape(ROW_COUNT_2,2).astype(np.int64)
            b+=r*cubic[p,c].astype(np.int64)
        def report(U):
            U%=p
            width=len(U)//6
            q={}
            for d in range(6):
                x=U[d*width:(d+1)*width]
                more=np.flatnonzero((x!=0).any(axis=-1))
                q[d]={'nonzero_rows':len(more),'first_witness':None if not len(more) else
                    {'row':int(d*width+more[0]),'residue':[int(j) for j in x[more[0]]]}}
            return q
        r=report(a);u=report(b)
        assert any(r[d]['nonzero_rows'] for d in (2,5)), 'the clean leading counterexample did not reproduce'
        fields[p]={'leading':r,'axis_retained_inner_cubic':u}
    print(json.dumps({
      'schema':'11d-primal-canonical-leading-actual-geometric-77-line-counterexample-v1',
      'coefficients':LINE,'source_evidence':evidence,'manifest_sha256':json.loads(raw)['manifest_sha256'],
      'fields':fields,
      'scope':'Nonzero diagnostic on a scalar-preserving gauge which the full actual geometrical hooks kill. This is not an ordinary physical obstruction.'},indent=2,sort_keys=True))


if __name__=='__main__':
    main()
