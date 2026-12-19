#!/usr/bin/env python3
"""Check structural-prune work, retained literal branch, and all raw norms."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np

from p05_full32_metric_d9_pruned_sector_dual import (
    A,N,P,Q,alternative,T,SMALL,LARGE,mix,projection_form,Budget)
from p05_full32_metric_d9_quotient_56 import Reader
from p05_full32_metric_b8_traceless_shapovalov import weyl


def main():
    p=ArgumentParser(description=__doc__)
    for name in ('preflight','result','table','branch','out'):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    p0,s,tab,ch=map(A.load,(a.preflight,a.result,a.table,a.branch))
    assert s['transient_left_table_recovery']==N.W.digest(a.preflight)
    large=p0['profiles'][1]
    small=s['profiles'][0]
    assert s['archived_large_preflight']==large and p0['profiles'][0]==small
    assert small['highest']==SMALL==s['bounded_route']
    assert large['highest']==LARGE and '2000003, 2000000' in large['blocker']
    assert small['budget_after_masks']+small['preflight_total']==Q.CAP
    assert small['preflight_total']==small['packet_prep']+sum(small['metered_parts'].values())
    assert s['total_moves']==small['packet_prep']+sum(s['metered_parts'].values())<=Q.CAP
    assert s['exterior']['retained_edges']+s['exterior']['discarded_edges']==s['metered_parts']['exterior_transition_candidates']
    assert N.W.digest(a.table)==s['left_table_sha256']==ch['table']
    assert N.W.digest(a.result)==ch['sector']
    d={(j,p):c for j,p,c in tab['values']}
    assert len(d)==s['exterior']['left_nonzero_dots']==793
    branch=ch['nontrivial_literal_branch']
    assert branch['root_path'] and branch['compared_nonzero']
    assert all(d.get((branch['node'],i),0)==v for i,v in branch['literal_packet_dots'])
    assert ch['with_comparison_moves']==s['total_moves']+ch['comparison_prep']+sum(ch['metered_parts'].values())
    assert ch['with_comparison_moves']<=Q.CAP
    d=Reader([])
    f,lo,hi,n=d.high(T,SMALL)
    U=Q.T.inverse(np.asarray(n['copy_normalization']['change_matrix'],dtype=np.int64))
    assert len(lo)==1 and len(hi)==small['right_copies']==10
    raw=[]
    for j,row in enumerate(s['normalized_raw_S']):
        assert row['id']==[T,SMALL,0,j,'full'] and row['orthogonal_to_raw']==U[j].tolist()
        v=mix(hi,U[j])
        q=projection_form(f,v,weyl(f,v))
        assert q==small['norm_units'][j] and row['norm_inverse']==pow(q,-1,P)
        raw.append(row['S'])
    assert ch['cached_S_controls']==s['cached_raw_block_controls']==raw[:2]==[0,0]
    assert all(x==0 for x in raw) and s['tested_block_zero_only_mod_prime']
    _,alt=alternative()
    assert alt['alternate_unit_75']==s['unit75']==34532
    out=dict(schema='p05-d9-structural-exterior-pruned-sector-audit-v1',ledger=N.W.digest(a.result),
             selected=SMALL,large_exterior_mask_stop=large['blocker'],left_copies=1,right_copies=10,
             literal_branch_packet_dots=len(branch['literal_packet_dots']),literal_nontrivial_root_path=branch['root_path'],
             checked_right_coefficients=s['right']['sampled_literal_right_coefficients'],
             raw_block_residues=raw,prime=P,only_modular_block_zero=True,
             unit75=34532,block_moves=s['total_moves'],with_literal_check_moves=ch['with_comparison_moves'],
             full_image_open=True)
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
