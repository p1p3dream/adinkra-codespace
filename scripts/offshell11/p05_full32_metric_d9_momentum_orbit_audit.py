#!/usr/bin/env python3
"""Replay the common 50-row rank certificate and the atlas coverage arithmetic."""
from argparse import ArgumentParser
from pathlib import Path
import gzip
import json

import numpy as np

import p05_full32_metric_d9_momentum_orbits as O
import p05_full32_metric_d9_momentum_orbit_join as J
import p05_full32_metric_d9_momentum_orbit_cartan as R

A,W=O.A,O.W
P=J.P


def main():
    a=ArgumentParser(description=__doc__)
    a.add_argument('atlas',type=Path)
    a.add_argument('atlas_receipt',type=Path)
    a.add_argument('join',type=Path)
    a.add_argument('schur',type=Path)
    a.add_argument('zero_source',type=Path)
    z=a.parse_args()
    summary=A.load(z.atlas_receipt)
    assert W.digest(z.atlas)==summary['atlas_sha256']
    atlas=json.loads(gzip.decompress(z.atlas.read_bytes()))
    blocks,totals=O.inventory(O.operators())
    # Normalize tuples before comparing to the archived JSON.
    assert json.loads(json.dumps(blocks))==atlas['blocks']
    assert all(summary[k]==v for k,v in totals.items())
    zero=next(q for q in blocks if q['contains_zero_control'])
    order=[q['pair'] for q in zero['orbits'] if q['labels']=='unjoined']
    assert order==[(17,19),(20,22),(24,26)] and zero['radical_size']==3
    new_live=sum(q['rows'] for q in zero['orbits'] if q['labels']=='unjoined')
    assert new_live==21
    target=A.check_rhs(z.zero_source)
    assert W.digest(z.zero_source)==J.ZERO_SHA and len(target)==91 and all(x==W.ZERO for x in target.values())
    rf=R.evaluator()
    relation=rf(O.CONTROL+(17,19))
    assert len(relation)==64 and relation=={k:W.mul(W.II,x) for k,x in rf(A.BETA).items()}

    b=A.load(z.join);q=A.load(z.schur)
    assert b['old_48']==O.BLOCK_SHA and b['old_D2']==O.D2_SHA
    assert q['bound_join']==W.digest(z.join) and q['rank']==2
    assert b['new_words']==[list(O.CONTROL+w) for w in order[1:]]
    assert b['old_minor_rows']==J.ROW_IDS
    M=np.array(b['gauge_columns'],dtype=np.int64).T
    pv=b['gauge_minor']['cols']
    assert [b['evaluated_columns'][v] for v in pv]==list(J.OLD_PIVOTS)
    u=M[:6,pv]
    assert J.determinant(u,P)==15196
    Y=M[6:,pv]@J.Q.T.inverse(u)%P
    assert q['baseline_row_coefficients']==Y.tolist()
    cols=[r[3] for r in q['schur_columns']]
    N=np.asarray(cols,dtype=np.int64).T
    j=q['schur_minor']['cols']
    assert N[:,j].tolist()==[[31202,52980],[24960,39883]]
    det=J.determinant(N[:,j],P)
    assert det==18556==q['schur_minor']['determinant']
    assert [(q['schur_columns'][i][0],*q['schur_columns'][i][1:3]) for i in j]==[('22100',0,0),('22200',0,0)]
    assert q['coupled_unit']==8949*15196*det%P==47199
    for item in q['fresh']:
        assert item['work']['total_moves']<=15000000
        assert max([item['work']['right']['peak']]+[r['peak'] for r in item['work']['left']])<=2000000

    width=R.width()
    assert width['compact_joint_upper']==128 and width['top_fibre_image_upper']==86
    print(json.dumps(dict(schema='p05-d9-momentum-signed-orbit-common-50-v1',
             old_common_rank=48,common_rank_lower=50,compact_joint_rank_upper=128,
             further_rank_budget=78,top_fibre_image_upper=86,old_gauge_minor=15196,
             new_schur_minor=det,new_schur_square=N[:,j].tolist(),joint_unit=47199,
             exact_target_is_zero_on_new_block=True,selected_block_radical=O.CONTROL,
             exact_Cartan_relation='new[0]=i*beta',Cartan_terms=64,
             unjoined_before={'orbits':4635,'literal_rows':90978},
             unjoined_after={'orbits':4635-len(order),'literal_rows':90978-new_live},
             compatible_new_literal_rows=new_live,
             source_zero=W.digest(z.zero_source),atlas=W.digest(z.atlas),
             reused_gauge_extensions=W.digest(z.join),schur=W.digest(z.schur),
             no_sealed_source_or_top_replay=True),indent=2,sort_keys=True))


if __name__=='__main__':
    main()
