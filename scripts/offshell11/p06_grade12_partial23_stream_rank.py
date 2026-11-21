#!/usr/bin/env python3
"""Exact all-row 23/29 grade12 source join with five s-dressed streams."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade18_geometric_stream_rank import all_rows,exact_rank,nullspace,sparse

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
GEO=P06/'curvature-fourform-grade12-geometric-stream-v1'
PART17=P06/'curvature-fourform-grade12-partial17-stream-v1'
EXTRA=P06/'curvature-fourform-grade12-partial23-stream-v1'
PART17_RECEIPT=P06/'actual-image-curvature-fourform-grade12-partial17-stream-rank.json'
REUSE=P06/'actual-image-curvature-fourform-grade12-five-s-dressed-grade16-reuse.json'
Q3=P06/'actual-image-curvature-fourform-grade12-q3-theta18-00100-copies.json'
OUT=P06/'actual-image-curvature-fourform-grade12-partial23-stream-rank.json'


def sha(path:Path)->str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main()->None:
    part17=json.loads(PART17_RECEIPT.read_text())
    reuse=json.loads(REUSE.read_text())
    q3=json.loads(Q3.read_text())
    assert all(x['passed'] for x in (part17,reuse,q3))
    assert len(part17['ordered_columns'])==17 and len(reuse['entries'])==5
    geo_names=part17['ordered_columns'][:9]
    hook_names=part17['ordered_columns'][9:]
    geo_manifest=json.loads((P06/'actual-image-curvature-fourform-grade12-geometric-manifest.json').read_text())
    hook_manifest=json.loads((P06/'actual-image-curvature-fourform-grade12-partial17-hook-manifest.json').read_text())
    geo_degrees=[x['formal_degree'] for x in geo_manifest['geometric_calibration_columns']]
    hook_degrees=[x['formal_degree'] for x in hook_manifest['new_typed_hook_columns']]
    cols=[sparse(GEO/f'{name}.bin',degree) for name,degree in zip(geo_names,geo_degrees)]
    cols += [sparse(PART17/f'{name}.bin',degree) for name,degree in zip(hook_names,hook_degrees)]
    name='q3-theta18-00100-extra';degree=14
    copy1=next(x for x in q3['entries'] if x['copy']==1)
    assert copy1['payload_support']==275808
    report_path=EXTRA/f'{name}.json';report=json.loads(report_path.read_text())
    assert report['passed'] and report['source_grade']==degree
    base=EXTRA/f'{name}.bin';h0=sha(base)
    extra_modes={}
    for mode in ('replay','memcheck','synccheck'):
        assert sha(EXTRA/f'{name}-{mode}.bin')==h0
        assert sha(EXTRA/f'{name}-{mode}.json')==sha(report_path)
        if mode!='replay':
            assert (EXTRA/f'{name}-{mode}.log').read_text().strip().endswith('ERROR SUMMARY: 0 errors')
        extra_modes[mode]=sha(EXTRA/f'{name}-{mode}.bin')
    mutation=EXTRA/f'{name}-mutation.bin'
    assert sha(mutation)!=h0
    cols.append(sparse(base,degree))
    for entry in reuse['entries']:
        cols.append(sparse(ROOT/entry['stream'],entry['formal_degree']))
    names=part17['ordered_columns']+[name]+[x['grade12_name'] for x in reuse['entries']]
    assert len(names)==len(cols)==23
    branches={}
    for branch,operator in (('plus',1),('minus',2)):
        rank,witness,count=exact_rank(cols,(operator,3))
        kernel=nullspace([x['row'] for x in witness],23)
        assert len(kernel)==23-rank
        assert all(sum(row[i]*v[i] for i in range(23))==0
                   for _,_,row in all_rows(cols,(operator,3)) for v in kernel)
        joined,jw,jcount=exact_rank(cols,(operator,3,0))
        branches[branch]={'C_rank':rank,'C_kernel_dimension':len(kernel),
                          'C_rows_checked':count,'C_integer_kernel_basis':kernel,
                          'C_witnesses':witness,'C_plus_Fhat_rank':joined,
                          'constrained_longitudinal120_image_rank':joined-rank,
                          'joint_rows_checked':jcount,'image_witnesses':jw[rank:]}
    receipt={'schema':'p06-grade12-partial23-stream-rank-v1','passed':True,
             'complete_grade12':False,'ordered_columns':names,'typed_columns':23,
             'source_family_dimension':29,'untyped_channels':6,
             'q3_extra_four_modes':{'primary_sha256':h0,'modes':extra_modes,
                                    'mutation_sha256':sha(mutation)},
             'branches':branches,
             'input_sha256':{str(p.relative_to(ROOT)):sha(p)
                             for p in (PART17_RECEIPT,REUSE,Q3)},
             'scope':'Exact all-row C_sigma/Fhat rank on 23 of 29 homogeneous grade12 strict regular sources at normalized nonnull p=z, including five s-dressed grade16 streams evaluated at s=1. Six channels and null selector remain open; no complete grade12 or off-shell claim.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))
    for branch,x in branches.items():
        print(branch,x['C_rank'],x['C_kernel_dimension'],x['constrained_longitudinal120_image_rank'])


if __name__=='__main__':main()
