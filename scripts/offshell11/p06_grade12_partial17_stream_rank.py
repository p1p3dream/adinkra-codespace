#!/usr/bin/env python3
"""Exact all-row grade12 nine-geometric plus eight-hook source screening."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade18_geometric_stream_rank import all_rows, exact_rank, nullspace, sparse

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
GEO=P06/'curvature-fourform-grade12-geometric-stream-v1'
RUN=P06/'curvature-fourform-grade12-partial17-stream-v1'
GEO_MANIFEST=P06/'actual-image-curvature-fourform-grade12-geometric-manifest.json'
HOOK_MANIFEST=P06/'actual-image-curvature-fourform-grade12-partial17-hook-manifest.json'
OUT=P06/'actual-image-curvature-fourform-grade12-partial17-stream-rank.json'


def sha(path:Path)->str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main()->None:
    geometric=json.loads(GEO_MANIFEST.read_text())
    hooks=json.loads(HOOK_MANIFEST.read_text())
    assert geometric['passed'] and hooks['passed']
    assert hooks['input_sha256'][str(GEO_MANIFEST.relative_to(ROOT))]==sha(GEO_MANIFEST)
    geo_entries=geometric['geometric_calibration_columns']
    hook_entries=hooks['new_typed_hook_columns']
    assert len(geo_entries)==9 and len(hook_entries)==8
    entries=[(entry,GEO) for entry in geo_entries]+[(entry,RUN) for entry in hook_entries]
    names=[entry['name'] for entry,_ in entries]
    degrees=[entry['formal_degree'] for entry,_ in entries]
    columns=[];modes={};reports={}
    for (entry,run),name,degree in zip(entries,names,degrees):
        primary=run/f'{name}.bin';report_path=run/f'{name}.json'
        report=json.loads(report_path.read_text())
        assert report['passed'] and report['source_grade']==degree
        assert report['matrix_cells']==report['matrix_checks']==1639960
        columns.append(sparse(primary,degree))
        hash0=sha(primary);mode_hashes={}
        for mode in ('replay','memcheck','synccheck'):
            mode_binary=run/f'{name}-{mode}.bin'
            mode_report=run/f'{name}-{mode}.json'
            assert sha(mode_binary)==hash0 and sha(mode_report)==sha(report_path)
            if mode in ('memcheck','synccheck'):
                assert (run/f'{name}-{mode}.log').read_text().strip().endswith('ERROR SUMMARY: 0 errors')
            mode_hashes[mode]=sha(mode_binary)
        mutant=run/f'{name}-mutation.bin'
        mutation_report=json.loads((run/f'{name}-mutation.json').read_text())
        assert mutation_report['passed'] and mutation_report['source_grade']==degree
        assert sha(mutant)!=hash0
        modes[name]={'normal_sha256':hash0,'four_mode_identity':mode_hashes,
                     'mutation_sha256':sha(mutant)}
        reports[name]={'image_nonzero':report['image_nonzero'],
                       'membership_nonzero':report['membership_nonzero'],
                       'mutation_membership_nonzero':mutation_report['membership_nonzero']}
    branches={}
    for branch,operator in (('plus',1),('minus',2)):
        rank,witness,row_count=exact_rank(columns,(operator,3))
        kernel=nullspace([x['row'] for x in witness],len(columns))
        assert len(kernel)==len(columns)-rank
        assert all(sum(row[i]*vector[i] for i in range(len(columns)))==0
                   for _,_,row in all_rows(columns,(operator,3)) for vector in kernel)
        joined,jw,jcount=exact_rank(columns,(operator,3,0))
        branches[branch]={'C_rank':rank,'C_kernel_dimension':len(kernel),
                          'C_rows_checked':row_count,'C_witnesses':witness,
                          'C_integer_kernel_basis':kernel,
                          'C_plus_Fhat_rank':joined,
                          'constrained_longitudinal120_image_rank':joined-rank,
                          'joint_rows_checked':jcount,'image_witnesses':jw[rank:]}
    receipt={'schema':'p06-grade12-partial17-stream-rank-v1','passed':True,
             'complete_grade12':False,'ordered_columns':names,
             'source_family_dimension':29,'typed_columns':17,'untyped_channels':12,
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (GEO_MANIFEST,HOOK_MANIFEST)},
             'modes':modes,'reports':reports,'branches':branches,
             'scope':'Exact all-row C_sigma/Fhat rank on nine geometric and eight typed hook regular descendants at p=z longitudinal120. Twelve nongeometric channels remain. No complete grade12 constrained kernel, null selector or universal inference.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))
    for branch,item in branches.items():
        print(branch,item['C_rank'],item['C_kernel_dimension'],item['constrained_longitudinal120_image_rank'],item['C_rows_checked'])


if __name__=='__main__':main()
