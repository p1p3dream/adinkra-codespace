#!/usr/bin/env python3
"""Exact all-row rank of the complete 38-channel grade-ten regular source."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade18_geometric_stream_rank import all_rows, exact_rank, nullspace, sparse

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
RUN=P06/'curvature-fourform-grade10-full38-stream-v1'
SOURCE=P06/'actual-image-curvature-fourform-grade10-full38-source-manifest.json'
GPU=P06/'actual-image-curvature-fourform-grade10-full38-gpu-run-manifest-v2.json'
OUT=P06/'actual-image-curvature-fourform-grade10-full38-stream-rank.json'


def sha(p:Path)->str:return hashlib.sha256(p.read_bytes()).hexdigest()


def main()->None:
    source,gpu=[json.loads(p.read_text()) for p in (SOURCE,GPU)]
    assert source['passed'] and gpu['passed'] and len(source['ordered_columns'])==38
    assert [e['payload_sha256'] for e in source['ordered_columns']]==[e['payload_sha256'] for e in gpu['ordered_columns']]
    columns=[];modes={}
    for e in gpu['ordered_columns']:
        base=RUN/f"column{e['index']:02d}"
        report=json.loads((RUN/f"column{e['index']:02d}-normal.json").read_text())
        assert report['passed'] and report['source_grade']==e['formal_degree']
        assert report['matrix_cells']==report['matrix_checks']==1639960
        primary=base.with_name(base.name+'-normal.bin')
        columns.append(sparse(primary,e['formal_degree']))
        mode_hashes={}
        for mode in ('replay','memcheck','synccheck'):
            binary=base.with_name(base.name+f'-{mode}.bin')
            mode_report=base.with_name(base.name+f'-{mode}.json')
            assert sha(binary)==sha(primary)
            assert sha(mode_report)==sha(base.with_name(base.name+'-normal.json'))
            if mode in ('memcheck','synccheck'):
                assert base.with_name(base.name+f'-{mode}.log').read_text().strip().endswith('ERROR SUMMARY: 0 errors')
            mode_hashes[mode]=sha(binary)
        mutant=base.with_name(base.name+'-mutation.bin')
        assert sha(mutant)!=sha(primary)
        mutant_report=json.loads(base.with_name(base.name+'-mutation.json').read_text())
        assert mutant_report['passed']
        modes[e['name']]={'normal_sha256':sha(primary),'other_mode_sha256':mode_hashes,
                          'mutation_sha256':sha(mutant)}
    results={}
    for branch,op in (('plus',1),('minus',2)):
        rank,witness,count=exact_rank(columns,(op,3))
        kernel=nullspace([x['row'] for x in witness],38)
        assert len(kernel)==38-rank
        assert all(sum(row[i]*vector[i] for i in range(38))==0
                   for _,_,row in all_rows(columns,(op,3)) for vector in kernel)
        joined,jw,jcount=exact_rank(columns,(op,3,0))
        results[branch]={'C_rank':rank,'C_kernel_dimension':len(kernel),
                         'C_rows_checked':count,'C_integer_kernel_basis':kernel,
                         'C_witnesses':witness,'C_plus_Fhat_rank':joined,
                         'constrained_longitudinal120_image_rank':joined-rank,
                         'joint_rows_checked':jcount,'image_witnesses':jw[rank:]}
        print(branch,rank,len(kernel),joined-rank,flush=True)
    report={'schema':'p06-grade10-full38-stream-rank-v1','passed':True,
            'complete_strict_regular_source_family':True,
            'ordered_columns':[e['name'] for e in source['ordered_columns']],
            'typed_columns':38,'four_mode_mutation':modes,'branches':results,
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (SOURCE,GPU)},
            'scope':'Complete homogeneous grade-ten strict regular-G4 source-level family, exact normalized-nonnull p=z longitudinal120 C_sigma and Fhat stream ranks. Null selector, image-only descent, mixed grades, poles and off-shell existence separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))


if __name__=='__main__':main()
