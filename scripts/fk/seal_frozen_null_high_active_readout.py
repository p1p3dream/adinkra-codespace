#!/usr/bin/env python3
"""Use the actual physical four-form at high active PBW degree for a chart section."""
import argparse
from itertools import combinations
import json
from math import comb
from pathlib import Path

import numpy as np

from evaluate_frozen_null_next_frame_potentials import action
from seal_corrected_line_generic_cubic_origin import P, coo, cols
from verify_frozen_physical_A3_socle_head import paths, physical_fields
from verify_descendant_prolongation_certificate import sha

LABELS=dict(low_0_1=(0,1),low_0_1_2=(0,1,2),high_15_16=(15,16),high_14_15_16=(14,15,16))
RANKS=dict(low_0_1=212,low_0_1_2=256,high_15_16=212,high_14_15_16=256)


def stage(root,out):
    out.mkdir(parents=True,exist_ok=True)
    files=paths(root)
    data={k:json.loads(p.read_text()) for k,p in files.items()}
    _, values, _=physical_fields(files,data)
    labels=sorted(set().union(*(a.keys() for a in values)))
    assert len(labels)==84 and all(not m.bit_count()%2 for m,a in enumerate(values) if a)
    trace=np.zeros((256,84),dtype=np.int64)
    def reduceq(x):
        return (x.numerator*pow(x.denominator,-1,P))%P
    for j,l in enumerate(labels):
        for m,a in enumerate(values):
            z=a.get(l)
            if z:trace[m,j]=(reduceq(z[0])+16*reduceq(z[1]))%P
    v,re,im=action(tuple(range(16)))
    assert np.array_equal(v,np.arange(256))
    phase=tuple((int(a),int(b)) for a,b in zip(re,im,strict=True))
    assert len({phase[i] for i in range(256) if not i.bit_count()%2})==1
    assert len({phase[i] for i in range(256) if i.bit_count()%2})==1

    batches={}
    for k,ds in LABELS.items():
        M=[]
        for n in ds:
            for I in combinations(range(16),n):
                v,re,im=action(I)
                # action() lists the input index and coefficient for each
                # destination, not the destination for each input.
                A=((re+16*im)[:,None]*trace[v])%P
                M.append(A)
        mat=np.column_stack(M)
        assert mat.shape==(256,84*sum(comb(16,n) for n in ds))
        batches[k]=coo(out/(k+'.coo'),cols(mat),len(mat))
    out.joinpath('manifest.json').write_text(json.dumps(dict(schema='11d-frozen-null-physical-high-active-readout-stage-v1',
                    prime=P,imaginary_sqrt_minus_one=16,fock_even_nonzero_threeform_slots=84,
                    input_sha256={k:sha(p) for k,p in files.items()},
                    high_and_low_degree_shapes=batches),indent=2,sort_keys=True)+'\n')


def seal(root, manifest, gpu, output):
    m=json.loads(manifest.read_text())
    g=json.loads(gpu.read_text())
    assert g['stage_sha256']==sha(manifest) and g['prime']==P==m['prime']
    assert m['input_sha256']=={k:sha(p) for k,p in paths(root).items()}
    for key,value in RANKS.items():
        x=g['cases'][key]; s=m['high_and_low_degree_shapes'][key]
        assert (x['rank'], x['rows'],x['columns'],x['prime'],x['input_sha256'])==(value,s['rows'],s['columns'],P,s['sha256'])
    support=root/'physical-dual-typed-first-local-gauge-20261119'/'frozen-null-supported-lift-bound.json'
    literal=root/'physical-dual-typed-first-local-gauge-20261119'/'frozen-full-null-physical-lift-typed-20261119.json'
    o=json.loads(support.read_text())
    assert o['inputs_sha256']['literal_null_lift']==sha(literal)
    assert o['forward_source_pole_in_t']==12 and o['chart_denominator_exponent_in_a']==15
    # Form rows that select p_* wedge a transverse triple have one t^-2.
    # All sixteen plus spin rows must use the sixteen plus columns in
    # inverse transport, so the minus rows cannot use its shear block.
    # A selected minus row contributes t^1, for each of 14,15,16 labels.
    val=[j-16-2 for j in LABELS['high_14_15_16']]
    pole=-min(val)
    bound=(o['forward_source_pole_in_t']+pole)//2
    assert val==[-4,-3,-2] and bound==8
    laplacian=[2*j*(11+2*(bound-2*j)+2*(j-1)) for j in range(1,bound//2+1)]
    assert all(v>0 for v in laplacian)
    out=dict(schema='11d-frozen-null-physical-high-active-lift-bound-v1',
             inputs_sha256=dict(stage=sha(manifest),device_rank=sha(gpu),supported_lift=sha(support),literal_lift=sha(literal)),
             fourform_readout_modular_ranks=RANKS,right_active_column_dimension=256,
             full_readout_rank_in_characteristic_zero=256,
             selected_exterior_degrees_of_active_PBW=list(LABELS['high_14_15_16']),
             selected_reference_radical_degree=16,
             inverse_readout_t_exponents=val,forward_source_pole_in_t=12,inverse_selected_fourform_readout_pole_in_t=pole,
             finite_vertex_defect_annihilated_by_momentum_ideal_power=bound,
             degree_8_null_coordinate_ring_dimension=comb(bound+10,10)-comb(bound+8,10),
             degree_8_apolar_harmonic_factors=laplacian,
             scope='Unchanged selected physical solution image on the full exact null cone. This does not show that the vertex defect exists or supply an off-shell gauge lift.')
    output.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    s=p.add_subparsers(dest='mode',required=True)
    for name,ks in (('stage',('results','out')),('seal',('results','manifest','gpu','out'))):
        a=s.add_parser(name)
        for k in ks:a.add_argument(k,type=Path)
    a=p.parse_args()
    if a.mode=='stage':stage(a.results,a.out)
    else:seal(a.results,a.manifest,a.gpu,a.out)


if __name__=='__main__':
    main()
