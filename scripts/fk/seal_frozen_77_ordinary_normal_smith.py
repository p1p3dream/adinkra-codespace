#!/usr/bin/env python3
"""Bind the corrected 77-column ordinary descent normal factors to literal receipts."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


TRACES=(15,17,19,21)
X=[[1,8,0],[2,-4,0],[15,-1,0],[16,1,0],[17,1,0],[18,-1,0]]


def h(path):
    return sha256(path.read_bytes()).hexdigest()


def gmul(a,b,p):
    return ((a[0]*b[0]-a[1]*b[1])%p,(a[0]*b[1]+a[1]*b[0])%p)


def det3(m,p):
    ans=[0,0]
    for i,j,k,s in ((0,1,2,1),(1,2,0,1),(2,0,1,1),(2,1,0,-1),(0,2,1,-1),(1,0,2,-1)):
        z=gmul(gmul(m[0][i],m[1][j],p),m[2][k],p)
        ans=[(a+s*b)%p for a,b in zip(ans,z,strict=True)]
    return ans


def field(path,p):
    raw=path.read_bytes()
    v=np.frombuffer(raw,dtype='<u4').reshape(4096,2)
    assert np.all(v<p)
    return v


def einstein_conformal_unit():
    eta=[-1]+[1]*10
    def metric(a,b):
        return eta[a] if a==b else 0
    n=[Fraction(1,2)]*2+[0]*9
    out=[]
    for q in (Fraction(0),Fraction(1),Fraction(-3,2)):
        p=[1-q/4,1+q/4]+[0]*9
        assert sum(s*x*x for s,x in zip(eta,p))==q
        assert sum(c*x for c,x in zip(n,p))==1
        assert sum(s*x*x for s,x in zip(eta,n))==0
        def R(a,b,c,d):
            return (p[a]*p[c]*metric(b,d)-p[b]*p[c]*metric(a,d)
                    -p[a]*p[d]*metric(b,c)+p[b]*p[d]*metric(a,c))
        ric=[[sum(eta[a]*R(a,b,a,d) for a in range(11)) for d in range(11)] for b in range(11)]
        sc=sum(s*ric[a][a] for a,s in enumerate(eta))
        G=[[ric[b][d]-sc*metric(b,d)/2 for d in range(11)] for b in range(11)]
        assert all(G[b][d]==9*(p[b]*p[d]-q*metric(b,d)) for b in range(11) for d in range(11))
        check=sum(n[b]*n[d]*G[b][d] for b in range(11) for d in range(11))
        assert check==9
        out.append(str(check))
    return out


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('root',type=Path)
    args=ap.parse_args()
    root=args.root
    corrected=root/'post-hook-physical-x5-full-joint-77-20261119'/'B5-10001-correction'
    at=corrected/'ordinary-null-weyl-77'/'full-direct-joint-77'
    t=at/'generic-trace-deflation'
    phase=root/'physical-fk-corrected-line-origin-flux-20261119'
    prolong=root/'physical-fk-unchanged-descendant-prolongation-20261119'
    files={
        'null':at/'verified-null-kernel.json', 'null_independent':at/'independent-local-replay.json',
        'trace':t/'trace/sealed.json', 'trace_T':t/'local-rank-76-replay.json',
        'generic':t/'spacelike/local-generic-exact-replay.json',
        'completed_line':at/'unique-generic-line-unchanged-offshell-obstruction.json',
        'literal_R_at_null':corrected/'null-rarita-fast/sealed.json',
        'literal_scale_at_null':corrected/'null-scale/sealed.json',
        'literal_G_at_null':corrected/'ordinary-weyl-candidate/ordinary-g4-null/proof/sealed.json',
        'origin':phase/'sealed.json',
        'source_gauge_module':root/'physical-fk-scalar-source-origin-20261119'/'sealed.json',
        'scale_hessian':at/'no-arbitrary-scale-completion'/'scale-hessian.json',
        'scale_joint_kernel':at/'no-arbitrary-scale-completion'/'exact-scale-matter-kernel.json',
        'literal_frame_no_scale':at/'no-arbitrary-scale-completion'/'sealed.json',
        'null_euler':prolong/'null-euler-verifier.json',
        'radical_rhs':prolong/'reduced-null-physical-module-verification-v2.json',
    }
    f={k:json.loads(v.read_text()) for k,v in files.items()}
    assert f['null']['exact_rank']==f['null_independent']['exact_rank']==72
    assert f['null_independent']['Weyl_G4_and_Rarita_ranks']==[36,35,1]
    n=f['null']['proven_joint_kernel_basis']
    assert [e['free_column'] for e in n]==[15,17,18,19,21]
    for e in n:
        if e['free_column']!=18:
            assert e['exact_source_zero_by_linearity'] and e['vector']==[[e['free_column'],1,0]]
        else:
            assert e['vector']==[[j,-v,-i] for j,v,i in X if j not in TRACES]
    assert all(f['trace']['source_columns'][str(j)]['same_exact_factor_across_all_pairs'] for j in TRACES)
    assert f['trace']['detraised_full_Weyl_gauge_rank_lower_bound']==3
    assert [0,1,'1'] in f['trace']['invariant_q']
    assert f['trace_T']['detraised_rank_receipt_sha256']==h(files['trace'])
    assert f['trace_T']['trace_direction_literal_Weyl_zero_globally']
    assert f['trace_T']['trace_direction_global_four_form_descent_rejected']
    minor=f['trace']['minor']
    p=minor['prime']
    paths={}
    columns=[]
    for i in minor['columns']:
        pp=t/f'trace/dep{i}/weyl-c00-p{p}.rows'
        paths[str(i)]=pp
        columns.append(field(pp,p)[minor['rows']])
    m=np.stack(columns,axis=1).tolist()
    determinant=det3(m,p)
    assert determinant==minor['determinant'] and any(determinant)
    for kind in ('ordinary-weyl','ordinary-fourform'):
        paths[kind]=t/f'relation/{kind}/residual.jsonl'
        assert h(paths[kind])==f['trace_T']['uncompressed_residuals'][kind]['sha256']
        fields=[json.loads(x) for x in paths[kind].read_text().splitlines()]
        counts=[sum(x['all_nonzero_rows_by_PBW_degree_0_32']) for x in fields]
        assert len(fields)==8 and all(x['kind']=='ordinary-null-scalar-residual' and x['errors']==0 for x in fields)
        assert counts==([0]*8 if kind=='ordinary-weyl' else [4886552]*8)
    projected=t/f'relation/ordinary-fourform/weyl-c00-p{p}.rows'
    gcol=field(projected,p)
    gkey=int(np.flatnonzero(np.any(gcol!=0,axis=1))[0])
    gval=gcol[gkey].tolist()
    paths['T_four_form_projected']=projected
    assert any(gmul(determinant,gval,p))
    assert f['generic']['rank_characteristic_zero']==76 and f['generic']['kernel_dimension']==1
    assert f['completed_line']['generic_kernel']==[X]
    assert f['completed_line']['null_conformal_completion']==0
    assert Fraction(f['completed_line']['null_Rarita_literal_witness']['coefficient'])==Fraction(2816,3)
    assert f['completed_line']['inputs']['literal_null_Rarita']==h(files['literal_R_at_null'])
    assert f['completed_line']['inputs']['null_scale']==h(files['literal_scale_at_null'])
    assert f['origin']['prior_evidence_sha256']['literal_null_fourform']==h(files['literal_G_at_null'])
    assert f['origin']['arbitrary_base_change_with_exact_p_squared_zero']['W_squared_constant_split_injective_columns']==1760
    assert f['null_euler']['psi_image_dimension']==128
    assert f['null_euler']['null_euler']['psi']['all_descendant_polarizations_annihilated']
    assert f['radical_rhs']['radical_equations_automatic_on_Euler_psi']
    assert f['literal_frame_no_scale']['frame_Rarita_witness_radical_degree']==10
    assert f['literal_frame_no_scale']['frame_four_form_zero_on_pinned_null_fibre']
    hs=f['scale_hessian']
    assert hs['strictly_transverse_four_form_test_rows']==84
    assert hs['active_matrix_columns']-hs['active_matrix_rank']==9
    assert hs['antisymmetric_prolongation_rank']==hs['first_prolongation_columns']==144
    assert f['scale_joint_kernel']['radical_Hessian_zero']
    assert hs['scale_Rarita_radical_word_counts'][0]==228
    assert hs['strict_Rarita_scale_output_has_radical_degree_at_least']==16
    unit_cols=[j for j in range(77) if j not in (*TRACES,18)]
    assert len(unit_cols)==72 and next(v for j,v,_ in X if j==18)==-1
    out=dict(schema='11d-corrected-fixed77-ordinary-normal-smith-v1',
        input_sha256={k:h(v) for k,v in (files|paths).items()},
        construction={'unit_source_columns':unit_cols,'trace_source_columns':TRACES,'global_ordinary_kernel_vector':X,
            'ordinary_null_original_character_degree':16,'deflated_null_character_degree':12,
            'character_separation_requires_covariance_and_homogeneous_trace_division':True},
        characteristic_zero_null_rank_by_independent_character={'ordinary_unit_columns':72,'four_deflated_trace_columns':4},
        independent_arithmetic={'prime':p,'deflated_weyl_minor':determinant,'deflated_T_G4_bucket':gkey,
            'deflated_T_G4_value':gval,'deflated_weyl_and_G4_triangular_minor':gmul(determinant,gval,p),
            'nonzero_Rarita_coefficient_on_canonical_X':'2816/3'},
        smooth_normal_ordinary_descent={'unit':72,'q':4,'zero_input_factors':1},
        smooth_normal_canonical_descendant_and_descent={'unit':73,'q':4,'zero_input_factors':0},
        exact_smooth_null_unchanged_descendant_with_arbitrary_scale={
            'all_lower_radical_scale_degrees_rejected':list(range(15)),
            'scale_Rarita_witness_row_minimum_radical_degree':16,
            'frame_Rarita_witness_radical_degree':10,
            'no_scale_cancels_nonzero_frame_line':True},
        smooth_normal_full_physical_operator_test={
            'conformal_extra_scale_Einstein_normal_component':einstein_conformal_unit(),
            'conformal_Einstein_degree_bound_on_normal_slice':2,
            'arbitrary_scale_forced_to_canonical_by_Einstein':True,
            'nonzero_operator_survivor':False},
        scope='The corrected fixed 77 coefficient family and physical operator equations near the nonzero null orbit. For descent plus unchanged descendant alone, the normal Smith factors use canonical compensation. No origin, field-solution, or unrestricted physical F/K claim.')
    print(json.dumps(out,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
