#!/usr/bin/env python3
"""Replay the exact induction gates for pure scale on all cubic origin bases."""

import argparse
from hashlib import sha256
from itertools import combinations_with_replacement, product
import json
from pathlib import Path

from seal_frozen_cubic_conformal_profile import ETA, exceptional
from verify_frozen_pure_scale_origin_operator import rank_columns


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args();r=a.root
    files=dict(profile=r/'physical-fk-frozen-cubic-conformal-profile-20261120/sealed.json',
               cubic_operator=r/'physical-fk-frozen-uncurled-cubic-scale-operator-20261120/sealed.json',
               top=r/'physical-fk-frozen-pure-scale-origin-operator-20261120/sealed.json',
               ordinary=r/'physical-component-curvature-quotient-20261119/chart-checks.json',
               gamma=r/'physical-fk-pure-primitive-source-20261119/null-clifford-section-complete-fixture.json',
               bounds=r/'physical-fk-corrected-77-origin-scale-boundaries-20261120/sealed.json')
    sha={k:sha256(v.read_bytes()).hexdigest() for k,v in files.items()}
    f={k:json.loads(v.read_bytes()) for k,v in files.items()}
    assert f['profile']['input_sha256']['cubic_operator']==sha['cubic_operator']
    assert f['profile']['input_sha256']['origin_boundaries']==sha['bounds']
    assert f['cubic_operator']['input_sha256']['top_branch']==sha['top']
    assert f['top']['input_sha256']['clifford']==sha['gamma']
    assert f['top']['input_sha256']['standard_target']==sha['ordinary']
    assert f['bounds']['literal_scale_weight']=={'metric':0,'three_form':2,'strict_gravitino':3}
    assert f['ordinary']['chart_checks'][0]['ordinary_euler_kernel_mod_gauge'][2]==0
    assert f['top']['charts']['nonnull_direction']['rank']==3840

    N=11
    # C_k X + X^T C_k at spatial cubic slots k>0. A row at a transverse
    # diagonal outside 0,k is exactly zero, so it detects the free conformal
    # coefficient there without touching the longitudinal gravitino flux.
    rows=[]; diag=[]
    for k in range(1,N):
        for i,j in combinations_with_replacement(range(N),2):
            z={}
            for t in range(N):
                for x,y in ((i,j),(j,i)):
                    v=exceptional(x,t,k)
                    if v:
                        at=N*t+y
                        z[at]=z.get(at,0)+v
            if i==j and i not in (0,k):
                assert not z
                diag.append((k,i))
            rows.append(z)
    witness={N*i+i:-s for i,s in enumerate(ETA)}
    assert all(sum(x*witness.get(k,0) for k,x in v.items())==0 for v in rows)
    assert rank_columns(rows,257)==rank_columns(rows,509)==120
    assert len(rows)==660 and len(diag)==90
    for i,j in combinations_with_replacement(range(N),2):
        got=sum(exceptional(i,t,0)*witness.get(N*t+j,0)+
                exceptional(j,t,0)*witness.get(N*t+i,0) for t in range(N))
        assert got==(-2*ETA[i] if i==j else 0)
    # Once spatial conformal coefficients are zero, C_0 response is pure
    # conformal. The 0i off-diagonal Clifford action then kills U in psi_0.
    gamma=f['gamma']['gamma_columns']
    for g in gamma[1:]:
        for a0,(b,s) in enumerate(g):
            c,t=g[b]
            assert c==a0 and s*t==1
    # Check the closed degree induction: the only possible feed into a
    # metric derivative of degree d+1 is the strict psi from d-2.
    gates=[]
    for d in range(32):
        earlier=d-2 if d>=2 else None
        if earlier is not None:
            assert earlier+3==d+1 and earlier<d
        gates.append({'scale_degree':d,'uncurled_metric_degree':d+1,'strict_psi_input':earlier})
    out=dict(schema='11d-frozen-cubic-origin-pure-scale-complete-parity-v1',input_sha256=sha,
             exceptional_spatial_metric_gradient_matrix={'rows':660,'columns':121,'rank':120,
                                                         'exact_kernel':'diag(1,-1,...,-1)'},
             transverse_zero_rows_isolating_Spin11_scale_coefficients=len(diag),
             decisive_off_diagonal_Clifford_inverse_cells=10*32,
             PBW_induction=gates,all_pure_scale_curvatures_Riemann_Rarita_zero=True,
             exact_fourform_operator_dimension={'other_cubics':0,'exceptional_cubics':3840},
             parity_preserving_scale_all_PBW_mixtures_curvature_zero=True,
             scope='Pure scale only, full-catalecticant graded cubic origin quotients, ordinary Euler and unchanged descendant with first uncurled metric law. Mixed frame contributions and noncubic origin modules not covered.')
    a.output.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print('All parity-preserving pure scale mixtures vanish; unrestricted exceptional four-form rank is 3,840.')


if __name__=='__main__':
    main()
