#!/usr/bin/env python3
"""Check a non-root packet branch against literal exterior descent."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np

from p05_full32_metric_d9_pruned_sector_dual import (
    A,N,P,Q,inputs,alternative,Compressed,T,SMALL,Budget,graph,literal_check)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('sector',type=Path)
    p.add_argument('table',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    s,tab=map(A.load,(a.sector,a.table))
    assert s['bounded_route']==SMALL and s['left_table_sha256']==N.W.digest(a.table)
    assert s['cached_raw_block_controls']==[0,0]
    ext,ac=alternative()
    W=np.asarray(ext['s_functional'],dtype=np.int64)
    use=np.flatnonzero(W)
    words,_=inputs()
    d=Compressed([words[42+j] for j in use],W[None,use],(1,),lambda _:None)
    b=(T,SMALL,0,0,'full')
    f,lo,_,_,(pk,r),_=d.prep(b)
    pl=Q.FactoredPlan(f,tuple(map(int,SMALL)),{a[2] for a in pk})
    rows,_,_=graph(pl,pk)
    v={(j,p):a for j,p,a in tab['values']}
    nodes={j for j,p in v if pl.path[j][1]>=0}
    assert nodes
    cc=Budget(s['total_moves']+r['pre_moves'])
    res=literal_check(f,pl,pk,lo[0],rows,v,nodes,cc)
    assert res['root_path'] and res['compared_nonzero']
    out=dict(schema='p05-d9-pruned-sector-literal-branch-v1',sector=N.W.digest(a.sector),
             table=s['left_table_sha256'],whole_block_moves=s['total_moves'],comparison_prep=r['pre_moves'],
             metered_parts=cc.note(),with_comparison_moves=cc.used,nontrivial_literal_branch=res,
             cached_S_controls=[0,0],prime=P)
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
