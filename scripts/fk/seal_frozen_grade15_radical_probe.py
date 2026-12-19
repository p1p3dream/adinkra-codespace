#!/usr/bin/env python3
"""Verify exact grade-15 extremal ranks and the frozen radical nilpotence index."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from seal_frozen_literal_highest import inventory
from seal_frozen_null_right_charge_bridges import rref
from stage_frozen_grade15_radical_probe import RADICAL_POWER, WEIGHT, stage
from stage_frozen_literal_highest import LiteralPackets
from verify_descendant_prolongation_certificate import sha


def read(f):
    return json.loads(f.read_bytes())


def verify(root,source_dir,source_stage,source_gpu,augmented_dir,augmented_stage,augmented_gpu):
    rel=root/'physical-dual-typed-first-local-gauge-20261119'
    paths=dict(clifford=root/'physical-fk-pure-primitive-source-20261119'/'null-clifford-section-complete-fixture.json',
               character=rel/'frozen-null-flat-source-all-grades-20261119'/'positive-normal-rank-floor.json',
               grade17=rel/'frozen-null-g17-literal-normal-tiles-20261119'/'sealed.json',
               source_stage=source_stage,source_gpu=source_gpu,augmented_stage=augmented_stage,augmented_gpu=augmented_gpu)
    char=read(paths['character'])['graded_bounds_on_minimal_active_column']['15']
    missing={tuple(w):(n,d) for w,n,d in char['target_multiplicity_shortfall_by_weight']}
    assert missing=={(12,0,0,0):(1,2508),(14,2,0,0):(1,33957),(16,0,0,0):(1,9867)}
    assert char['forced_target_codimension']==sum(d for _,d in missing.values())==46332
    g17=read(paths['grade17'])
    assert g17['fourth_residue_two_row_complete'] and g17['null_precursor_radical_nilpotence_bounds']==[9,11]
    assert g17['grade17_rank']['all_literal_rows_reached']
    inv=inventory(root,15,[source_gpu],staged=source_dir)
    assert inv['reachable_flat_matter_rank_upper_bound_regular_PBW']==0
    src={tuple(b['doubled_highest_weight']):b for b in read(source_gpu)['blocks']}
    assert set(src)=={(12,0,0,0),(14,2,0,0)}
    for w,b in src.items():
        top=b['highest_weight_joint_target_ceiling']-missing[w][0]
        assert b['joint_rank_lower_bound']==b['independent_structural_cap_override']==top
    assert src[WEIGHT]['joint_rank_lower_bound']==11
    replay=read(augmented_stage)
    a,=replay['blocks']
    b,=read(augmented_gpu)['blocks']
    assert tuple(a['doubled_highest_weight'])==WEIGHT and b['includes_artificial_target_probes']
    assert replay['inputs']==read(source_gpu)['inputs']==read(augmented_gpu)['inputs']
    assert a['source_only_sampled_columns']==src[WEIGHT]['sampled_source_count']
    assert len(a['artificial_target_coordinate_rows'])==16
    assert a['artificial_target_probe_power']==RADICAL_POWER==10
    assert b['joint_rank_lower_bound']==b['highest_weight_joint_target_ceiling']==12
    assert b['GPU_projector']['simple_raising_residual']==0
    for k in ('input','plan'):
        stored=augmented_dir/'w-12_0_0_0'/f'{k}.bin'
        assert sha(stored)==b[f'{k}_sha256']==a[f'{k}_sha256']
        assert a[f'original_{k}_sha256']==src[WEIGHT][f'{k}_sha256']
    with TemporaryDirectory() as d:
        tmp=Path(d)
        stage(paths['clifford'],source_dir,source_stage,tmp,tmp/'stage.json')
        assert read(tmp/'stage.json')==replay
    Q=LiteralPackets(read(paths['clifford']),257,16,5)
    for w,dr,rep,want in (
        (WEIGHT,source_dir,src[WEIGHT],11),
        ((14,2,0,0),source_dir,src[(14,2,0,0)],2),
        (WEIGHT,augmented_dir,a,12),
    ):
        fn=dr/('w-'+'_'.join(map(str,w)))/'input.bin'
        m,n=rep['raw_target_with_redundant_U'],rep['sampled_source_count']
        A=np.fromfile(fn,dtype='<u2').reshape(m,n)
        P=Q.project(w,A)
        assert len(rref(P.astype(np.int64),257)[1])==want
    return dict(schema='11d-frozen-grade15-radical-nilpotence-v1',
                input_sha256={k:sha(p) for k,p in paths.items()},
                grade=15,source_exact_ranks_by_doubled_weight={'12,0,0,0':11,'14,2,0,0':2,'16,0,0,0':0},
                character_forced_deficit_minimal_active_column=46332,
                character_forced_deficit_regular_PBW_column=46332*256,
                extremal_augmented_rank=12,radical_probe_degree=10,literal_target_probes=16,
                independently_replayed_cpu_ranks=[11,2,12],
                exact_radical_nilpotence_index=11)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','source_dir','source_stage','source_gpu','augmented_dir','augmented_stage','augmented_gpu'):
        p.add_argument(k,type=Path)
    print(json.dumps(verify(**vars(p.parse_args())),indent=2,sort_keys=True))
