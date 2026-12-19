#!/usr/bin/env python3
"""Audit the fixed-bank coordinate kernels without a root or source replay."""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import gzip
import json

from p05_full32_cartan_85_joint_low_augmentation_audit import rank

def sh(p):
    return sha256(p.read_bytes()).hexdigest()

def load(path):
    return [{(r,u,tuple(m)):F(c) for (r,u,m),c in x}
            for x in json.loads(gzip.decompress(path.read_bytes()))['columns']]

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('receipt',type=Path)
    a=ap.parse_args()
    d=json.loads(a.receipt.read_bytes())
    assert d['stage']=='fixed_bank_source_complete'
    s,t=d['fixed_stabilizer_bank'],d['ordered_source_bank']
    p,q=[a.receipt.with_name(x['file']) for x in (s,t)]
    assert sh(p)==s['sha256'] and sh(q)==t['sha256']
    A,B=load(p),load(q)
    assert (len(A),len(B))==(94,28)
    rows=[x['fixed_bank_row'] for x in d['root_pivot_rows']]
    assert len(rows)==61
    rows.extend(x['fixed_bank_row'] for x in d['coefficient_contraction_rows'])
    assert len(rows)==66
    mat=[]
    for v in rows:
        w={k:F(c) for k,c in v}
        mat.append([w.get(j,F(0)) for j in range(94)])
    assert rank(mat[:61])==61 and rank(mat)==66
    K=d['final_coordinate_kernel']
    assert len(K)==28 and rank(K)==28
    for c,v in zip(K,B):
        assert all(not sum(a*b for a,b in zip(c,r)) for r in mat)
        k=next(iter(v))
        assert v[k]==sum(x*y.get(k,0) for x,y in zip(c,A))
    print(json.dumps(dict(schema='p05-85-fixed-n7r1-coordinate-audit-v1',source_receipt=sh(a.receipt),
                          fixed_bank=sh(p),expanded_bank=sh(q),literal_constraint_rank=66,root_rank=61,
                          independent_kernel_vectors_checked=28,expanded_sample_sites=28,
                          no_root_or_dense_expansion_replay=True),indent=2,sort_keys=True))
if __name__=='__main__':
    main()
