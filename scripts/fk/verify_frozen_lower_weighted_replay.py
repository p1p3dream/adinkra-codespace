#!/usr/bin/env python3
"""Verify byte-identical literal matrices and roots under the faster staging path."""
import argparse
import json
from pathlib import Path

import numpy as np

from verify_descendant_prolongation_certificate import sha


def check(root):
    rows=[]
    for residue in (1,3):
        for w in ((7,7,7,3),(7,7,7,1),(9,7,5,1),(12,4,2,2)):
            rel=Path(f'r{residue}')/('w-'+'_'.join(map(str,w)))
            a,b=root/rel,root/'fast-replay'/rel
            f,g=a/'receipt.json',b/'receipt.json'
            x,y=[json.loads(p.read_bytes()) for p in (f,g)]
            keys=set(x)|set(y)
            for k in keys-{'exact_device_projections','independent_literal_scatter_checks','blocks_sha256'}:
                assert x[k]==y[k],(rel,k)
            raw=[]
            for path,r in ((a,x),(b,y)):
                q=path/'blocks.npz'
                assert sha(q)==r['blocks_sha256']
                raw.append(q)
            # np.savez_compressed is deterministic here, but compare the
            # actual signed arrays too rather than relying on container bytes.
            assert raw[0].read_bytes()==raw[1].read_bytes(),rel
            with np.load(raw[0],allow_pickle=False) as X, np.load(raw[1],allow_pickle=False) as Y:
                assert set(X.files)==set(Y.files)
                assert all(np.array_equal(X[k],Y[k]) for k in X),rel
                count=sum(X[k].size for k in X)
            p,q=(z['exact_device_projections'] for z in (x,y))
            assert set(p)==set(q),rel
            for grade in p:
                n=a/f'gpu-row-{grade}';m=b/f'gpu-row-{grade}'
                for file,k in (('plan.bin','plan_sha256'),('input.bin','input_sha256'),
                               ('projected.bin','projected_sha256')):
                    assert p[grade][k]==q[grade][k]==sha(n/file)==sha(m/file),(rel,grade,k)
                assert p[grade]['device']['simple_raising_residual']==q[grade]['device']['simple_raising_residual']==0
            controls=y['independent_literal_scatter_checks']
            assert len({tuple(c) for c in controls})==len(controls)>0,rel
            rows.append(dict(residue=residue,doubled_weight=w,literal_and_projected_cells=count,
                             exact_control_columns_checked=len(controls),projector_inputs=len(p),
                             reference_receipt_sha256=sha(f),optimized_receipt_sha256=sha(g),
                             exact_matrix_bundle_sha256=sha(raw[0])))
    return dict(schema='11d-frozen-lower-weighted-fast-replay-v1',all_matrix_and_gpu_files_equal=True,
                independent_scatter_columns=sum(x['exact_control_columns_checked'] for x in rows),
                device_row_inputs=sum(x['projector_inputs'] for x in rows),cases=rows)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('root',type=Path)
    print(json.dumps(check(a.parse_args().root),indent=2,sort_keys=True))
