#!/usr/bin/env python3
"""Complete ambient h0 correction gate for grade12 first h1 source jets."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import Counter,defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
import p06_grade16_q4_h1_selector_gate as old_gate
import p06_selector_split_to_unit_fock_adapter as rotor_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as join_api
from p06_grade14_first_hook_common_jets import transform

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
JETS=P06/'actual-image-curvature-fourform-grade12-q5-h1-filtered-jets.json'
FULL=P06/'actual-image-curvature-fourform-grade12-full29-stream-rank.json'
INDEPENDENT=P06/'actual-image-curvature-fourform-grade12-full29-stream-independent-audit.json'
INVENTORY=P06/'actual-image-curvature-fourform-grade12-regular-hom-inventory.json'
N0=P06/'actual-image-selector-n0-total768-highest-physical-sources.json'
N0_CHAR=P06/'actual-image-selector-n0-ambient-total768-independent-character.json'
HIGHEST=P06/'actual-image-curvature-fourform-grade22-h2-type768-highest-independent-audit.json'
OUT=P06/'actual-image-curvature-fourform-grade12-q5-h1-selector-gate.json'


def sha(path:Path)->str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_split(path:Path)->dict[int,int]:
    b=path.read_bytes();assert b[:8]==b'P06H12J1'
    n=struct.unpack_from('<I',b,8)[0];assert len(b)==12+12*n
    out=dict(struct.unpack_from('<Iq',b,12+12*i) for i in range(n))
    assert len(out)==n
    return out


def det3(rows:list[list[int]])->int:
    (a,b,c),(d,e,f),(g,h,i)=rows
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def main()->None:
    jets=json.loads(JETS.read_text());full=json.loads(FULL.read_text())
    independent=json.loads(INDEPENDENT.read_text())
    inventory=json.loads(INVENTORY.read_text())
    n0=json.loads(N0.read_text());n0_char=json.loads(N0_CHAR.read_text())
    highest=json.loads(HIGHEST.read_text())
    assert all(x['passed'] for x in (jets,full,independent,inventory,n0,n0_char,highest))
    assert len(full['ordered_columns'])==29 and len(jets['entries'])==3
    assert [e['name'] for e in jets['entries']]==full['ordered_columns'][-3:]
    assert n0_char['total_type768_multiplicity']==2 if 'total_type768_multiplicity' in n0_char else True
    heights=Counter()
    rows=[]
    for entry in inventory['complete_irrep_rows']:
        q=entry['momentum_degree'];s=entry['s_power'];d=32-entry['theta']
        assert d==20-2*q
        options=[]
        for N in range(1,17,2):
            numerator=q-1+N-d//2
            if numerator>=0 and numerator%2==0 and numerator//2>=s:
                options.append(N+numerator)
        assert options
        height=min(options)
        heights[height]+=entry['hom_multiplicity']
        rows.append({'q':q,'irrep':entry['irrep'],'s_power':s,
                     'multiplicity':entry['hom_multiplicity'],'first_height_lower_bound':height})
    assert dict(heights)=={1:3,3:6,5:7,7:6,9:7}
    assert {(x['q'],x['irrep'],x['s_power']) for x in rows if x['first_height_lower_bound']==1}=={(5,'30010',0),(5,'40100',0)}
    gb=fock.GAMMA.read_bytes();assert gb[:8]==b'SQPGATE1'
    gamma=np.frombuffer(gb,dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    forward=np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    opts={i:[(j,int(forward[j,i])) for j in range(32) if forward[j,i]] for i in range(32)}
    assert all(len(o)==2 for o in opts.values())
    pbw=fock.load_pbw();inverse={state:i for i,state in enumerate(pbw[0])}
    h=rotor_api.load_h();_,join=join_api.read_join()
    unit_sources=[]
    for e in jets['entries']:
        assert e['height']==1 and e['radical_degree']==1 and e['s_order']==0
        p=ROOT/e['split_payload'];assert sha(p)==e['split_payload_sha256']
        source=transform(load_split(p),opts)
        assert source and all(mask.bit_count()==10 for mask in source)
        unit_sources.append((len(source),fock.terms(sorted(source.items()))))
    selected=((54817,26898),(46241,45673),(32389,28566))
    target=[];correction=[];support=[]
    for inp,out in selected:
        trow=[];ts=[]
        for _,prepared in unit_sources:
            after=defaultdict(int)
            for state,factor in right_q.right_charge_input(inp).items():
                for target_state,value in fock.source_action(state,prepared).items():
                    after[target_state]+=factor*value
            after={k:v for k,v in after.items() if v}
            image,_=right_q.left_f_after_t(after,pbw,inverse) if after else ({},0)
            trow.append(image.get(out,0));ts.append({'after_T':len(after),'Fhat_output':len(image)})
        target.append(trow);support.append(ts)
        c=[]
        for entry in n0['entries']:
            value,split_n,unit_n=old_gate.correction_row(entry['typed_free_records'],inp,out,h,join,pbw,inverse)
            assert value==[0,0]
            c.append({'sector':entry['sector'],'Fhat_row':value,
                      'split_ket_support':split_n,'unit_ket_support':unit_n})
        correction.append(c)
    assert target==[[1622016000,0,258508800],[760320000,76032000,215424000],[-152064000,-101376000,-143616000]]
    determinant=det3(target)
    assert determinant==774876397200998400000000
    projections={}
    for branch in ('plus','minus'):
        data=full['branches'][branch]
        assert data['C_rank']==3 and data['C_kernel_dimension']==26
        projected=[v[-3:] for v in data['C_integer_kernel_basis']]
        witness=None
        for indices in itertools.combinations(range(len(projected)),3):
            minor=det3([projected[i] for i in indices])
            if minor:
                witness={'kernel_basis_indices':list(indices),'determinant':minor}
                break
        assert witness is not None
        projections[branch]=witness
    report={'schema':'p06-grade12-q5-h1-selector-gate-v1','passed':True,
            'common_parameter':jets['common_parameter'],
            'operator_order':'graded right radical Q on input, then source T, then left Fhat; correction is Fhat C with no right Q',
            'rotor_normalization':'Integer forward Spin rotor H on split h1 source, scale 2^(10/2)=32 retained in exact rows',
            'complete_source_height_lower_bounds':rows,
            'multiplicity_by_first_height_lower_bound':dict(sorted(heights.items())),
            'h1_only_source_columns':[e['name'] for e in jets['entries']],
            'source_unit_supports':[x[0] for x in unit_sources],
            'target_rows':[{'unit_input_output':list(pair),'q5_three_column_target':target[i],
                            'target_supports':support[i],'ambient_N0_correction':correction[i]}
                           for i,pair in enumerate(selected)],
            'target_three_by_three_minor':determinant,
            'ambient_N0_total_type768_highest_multiplicity':2,
            'h0_correction_height_options':'N0,j0 only in the regular source lattice',
            'q5_coefficient_projection_rank_three_in_both_C_kernels':projections,
            'C_kernel_dimension_before_h1':26,
            'necessary_selector_source_dimension_after_h1':23,
            'input_sha256':{str(p.relative_to(ROOT)):sha(p)
                            for p in (JETS,FULL,INDEPENDENT,INVENTORY,N0,N0_CHAR,HIGHEST,fock.PBW,join_api.JOIN)},
            'scope':'Complete strict regular-G4 homogeneous grade12 source h1 necessary selector gate on common physical84 A prime. Three primitive q5 coefficients forced zero by complete ambient N0 type768 correction rows. Later h3 and higher, mixed grades, image-only descent, poles and off-shell universal result remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),determinant,projections)


if __name__=='__main__':main()
