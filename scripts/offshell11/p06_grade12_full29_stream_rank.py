#!/usr/bin/env python3
"""Exact all-row source and image rank for the complete grade12 regular family."""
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
FINAL=P06/'curvature-fourform-grade12-final6-stream-v1'
PART23=P06/'actual-image-curvature-fourform-grade12-partial23-stream-rank.json'
FINAL_MANIFEST=P06/'actual-image-curvature-fourform-grade12-final6-hook-manifest.json'
REUSE=P06/'actual-image-curvature-fourform-grade12-five-s-dressed-grade16-reuse.json'
Q3=P06/'actual-image-curvature-fourform-grade12-q3-theta18-00100-copies.json'
OUT=P06/'actual-image-curvature-fourform-grade12-full29-stream-rank.json'


def sha(path:Path)->str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main()->None:
    part23=json.loads(PART23.read_text())
    final=json.loads(FINAL_MANIFEST.read_text())
    reuse=json.loads(REUSE.read_text())
    q3=json.loads(Q3.read_text())
    assert all(x['passed'] for x in (part23,final,reuse,q3))
    assert len(part23['ordered_columns'])==23 and len(final['new_typed_hook_columns'])==6
    part17_names=part23['ordered_columns'][:17]
    geo_names=part17_names[:9]
    hook_names=part17_names[9:]
    geo_manifest=json.loads((P06/'actual-image-curvature-fourform-grade12-geometric-manifest.json').read_text())
    hook_manifest=json.loads((P06/'actual-image-curvature-fourform-grade12-partial17-hook-manifest.json').read_text())
    geo_degrees=[x['formal_degree'] for x in geo_manifest['geometric_calibration_columns']]
    hook_degrees=[x['formal_degree'] for x in hook_manifest['new_typed_hook_columns']]
    cols=[sparse(GEO/f'{n}.bin',d) for n,d in zip(geo_names,geo_degrees)]
    cols += [sparse(PART17/f'{n}.bin',d) for n,d in zip(hook_names,hook_degrees)]
    extra_name='q3-theta18-00100-extra'
    cols.append(sparse(EXTRA/f'{extra_name}.bin',14))
    for entry in reuse['entries']:
        cols.append(sparse(ROOT/entry['stream'],entry['formal_degree']))
    assert len(cols)==23
    names=part23['ordered_columns'][:]
    assert names==part17_names+[extra_name]+[e['grade12_name'] for e in reuse['entries']]
    modes={}
    for entry in final['new_typed_hook_columns']:
        name=entry['name']; degree=entry['formal_degree']
        base=FINAL/f'{name}.bin'
        h0=sha(base)
        report_path=FINAL/f'{name}.json'
        report=json.loads(report_path.read_text())
        assert report['passed'] and report['source_grade']==degree
        mode_hashes={}
        for mode in ('replay','memcheck','synccheck'):
            p=FINAL/f'{name}-{mode}.bin'
            assert sha(p)==h0
            assert sha(FINAL/f'{name}-{mode}.json')==sha(report_path)
            if mode!='replay':
                assert (FINAL/f'{name}-{mode}.log').read_text().strip().endswith('ERROR SUMMARY: 0 errors')
            mode_hashes[mode]=sha(p)
        mutant=FINAL/f'{name}-mutation.bin'
        assert sha(mutant)!=h0
        cols.append(sparse(base,degree))
        names.append(name)
        modes[name]={'primary_sha256':h0,'modes':mode_hashes,'mutation_sha256':sha(mutant)}
    assert len(cols)==len(names)==29 and len(set(names))==29
    branches={}
    for branch,operator in (('plus',1),('minus',2)):
        rank,witness,count=exact_rank(cols,(operator,3))
        kernel=nullspace([x['row'] for x in witness],29)
        assert len(kernel)==29-rank
        assert all(sum(row[i]*v[i] for i in range(29))==0
                   for _,_,row in all_rows(cols,(operator,3)) for v in kernel)
        joined,jw,jcount=exact_rank(cols,(operator,3,0))
        branches[branch]={'C_rank':rank,'C_kernel_dimension':len(kernel),
                          'C_rows_checked':count,'C_integer_kernel_basis':kernel,
                          'C_witnesses':witness,'C_plus_Fhat_rank':joined,
                          'constrained_longitudinal120_image_rank':joined-rank,
                          'joint_rows_checked':jcount,'image_witnesses':jw[rank:]}
    receipt={'schema':'p06-grade12-full29-stream-rank-v1','passed':True,
             'complete_strict_regular_source_family':True,
             'ordered_columns':names,'typed_columns':29,
             'final_six_four_modes':modes,'branches':branches,
             'input_sha256':{str(p.relative_to(ROOT)):sha(p)
                             for p in (PART23,FINAL_MANIFEST,REUSE,Q3)},
             'scope':'Complete 29-channel homogeneous grade12 strict source-level regular-G4 family, exact normalized-nonnull p=z longitudinal120 C_sigma and Fhat stream ranks. Physical-null selector, image-only descent, mixed grades and poles are separate.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))
    for branch,x in branches.items():
        print(branch,x['C_rank'],x['C_kernel_dimension'],x['constrained_longitudinal120_image_rank'])


if __name__=='__main__':main()
