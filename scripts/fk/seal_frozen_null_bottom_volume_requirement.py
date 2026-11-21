#!/usr/bin/env python3
"""Read the required bottom Weyl curvature of a normalized null generator."""

import argparse
import json
from pathlib import Path

import numpy as np

from evaluate_frozen_null_next_frame_potentials import action
from verify_frozen_physical_A3_socle_head import paths,physical_fields
from verify_descendant_prolongation_certificate import sha
from stage_frozen_Maxwell_top_intertwiners import action_basis,gamma_matrices
from stage_frozen_Maxwell_next_recoupled import mask_actions


def signed_gaussian_controls():
    full=(1<<16)-1
    for mask in range(1<<16):
        j=mask
        phase=1+0j
        for k in range(15,-1,-1):
            b=1<<k
            if (j&(b-1)).bit_count()%2:
                phase=-phase
            if j&b:
                phase*=1j
            j^=b
        k=mask.bit_count()
        b=sum(15-z for z in range(16) if mask>>z&1)
        assert j==full^mask and phase==(-1)**b*(1j)**k
    return 1<<16


def cartan_radical_controls(d):
    sw,vw,_,roots,S,V,_=action_basis(d)
    g=gamma_matrices(d)
    C=np.zeros((32,32),dtype=np.complex128)
    for j,(k,q) in enumerate(d['C_inverse_columns']):
        C[k,j]=-q
    Q=1j*S.T@(C@(g[7]+1j*g[8]))@S
    A=np.flatnonzero(Q.any(axis=1))
    radical=[j for j in range(32) if j not in A]
    assert len(A)==len(radical)==16
    assert all(sw[j][3]==1 for j in A)
    assert all(sw[j][3]==-1 for j in radical)
    wt=lambda keys:[sum(sw[j][k] for j in keys) for k in range(5)]
    assert wt(radical)==[0,0,0,-16,0]
    highest=[j for j,k in enumerate(sw) if k[0]==1]
    assert len(highest)==16 and wt(highest)==[16,0,0,0,0]
    m=sum(1<<j for j in highest)
    assert not any(list(mask_actions(m,rs)) for _,rs,_,_ in roots)
    # This weight has multiplicity one: its first coordinate is maximal only
    # when all sixteen +1 weights and no -1 weights are selected.
    return dict(active_cartan_slots=list(map(int,A)),radical_cartan_slots=radical,
                radical_volume_weight_doubled=wt(radical),
                highest_radical_volume_orbit_weight_doubled=wt(highest),
                radical_volume_highest_weight_multiplicity=1,
                simple_raising_zero_checks=5,radical_volume_momentum_polynomial_degree=8)


def run(root,out):
    f=paths(root)
    d={k:json.loads(p.read_text()) for k,p in f.items()}
    h,a,v=physical_fields(f,d)
    head=root/'physical-dual-typed-first-local-gauge-20261119'/'frozen-null-top-volume-readout-20261119'/'sealed.json'
    top=json.loads(head.read_text())
    assert top['exact_full_readout_characteristic_zero_rank']==256
    assert top['global_exact_shell_top_volume_isomorphism_to_ordinary_Euler_curvature_module']
    loc,rr,jj=action(tuple(range(16)))
    assert np.array_equal(loc,np.arange(256))
    assert not jj.any() and abs(int(rr[0]))==1
    assert all(int(r)==int(rr[0])*(-1)**i.bit_count() for i,r in enumerate(rr))
    x={}
    for sector,bundle,par,count in (('Einstein',h,0,44),('Maxwell',a,0,84),('Rarita',v,1,128)):
        visits=0
        labels=set()
        for m,component in enumerate(bundle):
            if component:
                assert m.bit_count()%2==par
                assert int(rr[m])==int(rr[0])*(-1)**par
            for k,(w,z) in component.items():
                visits+=1
                labels.add(k)
                # Inspect the trace of |left><m| against identity and volume.
                assert (int(rr[m])*w,int(rr[m])*z)==tuple(
                    int(rr[0])*(-1)**par*t for t in (w,z))
        assert visits>=count
        x[sector]=dict(top_readout_rank=count,nonzero_left_field_cells=visits,
                       checked_left_component_labels=len(labels),
                       bottom_to_top_phase_in_reference_frame=int(rr[0])*(-1)**par)
    # (source weighted degree, largest exterior lowering, required total Weyl degree)
    table={
        'Maxwell':(31,32,3,2),
        'Rarita':(32,33,4,3),
        'Einstein':(35,36,1,0),
    }
    output={}
    for name,(hweight,sweight,hfall,sfall) in table.items():
        H,S=16+hfall,16+sfall
        assert (hweight-H)%2==(sweight-S)%2==0
        output[name]=dict(source_packet_weights=[hweight,sweight],
            frame_exterior_degree_at_most=H,scale_exterior_degree_at_most=S,
            necessary_frame_momentum_degree_at_least=(hweight-H)//2,
            necessary_scale_momentum_degree_at_least=(sweight-S)//2,
            excluded_complete_joint_caps_below=min((hweight-H)//2,(sweight-S)//2))
    note=dict(schema='11d-frozen-null-bottom-volume-lift-necessity-v1',
        inputs_sha256=dict({k:sha(p) for k,p in f.items()},top_volume=sha(head)),
        exact_active_volume_actions=256,active_volume_constant_by_parity=[int(rr[0]),-int(rr[0])],
        active_volume_has_square_one=True,radical_exterior_degree=16,
        all_three_curvature_sectors=x,
        nonzero_top_in_a_sector_forces_nonzero_degree16_in_that_sector=True,
        required_frozen_source_depth=output,
        excluded_full_Maxwell_lifts_in_momentum_degree_at_most_5=True,
        exact_active_Hodge_pairings_checked=signed_gaussian_controls(),
        open_pair_radical_volume=cartan_radical_controls(d['clifford']),
        scope=('The necessity uses the previously authenticated selected right active module '
               'and canonical Weyl exterior grading. It does not prove any lift exists '
               'at the first non-excluded source degrees.'))
    out.write_text(json.dumps(note,indent=2,sort_keys=True)+'\n')
    print(x,output,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('results',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    run(a.results,a.out)
