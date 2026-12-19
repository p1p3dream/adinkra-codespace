#!/usr/bin/env python3
"""Choose separating literal coordinates for the divided Rarita and metric rows."""

from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

import numpy as np

from count_frozen_Maxwell_top_packet import plus
from count_frozen_physical_anchor_packets import minus
from seal_frozen_divided_pair_fourform_rows import mover
from seal_frozen_universal_pair_kernels import solve
from stage_frozen_Maxwell_top_intertwiners import columns
from stage_frozen_universal_orthogonal_pair import GAMMA_PIN, operators
from stage_frozen_universal_pair_einstein import rarita_fibre, weyl_fibre


def setup(fixture):
    sw,vw,_,gram,roots=operators(fixture,"opposite")
    roots=roots[:-1]
    T=[i for i,w in enumerate(vw) if not w[0]]
    U=[i for i,w in enumerate(sw) if w[0]==1]
    D=[i for i,w in enumerate(sw) if w[0]==-1]
    hi=sum(1<<i for i in U)
    assert len(T)==9 and len(U)==len(D)==16
    L=[a[np.ix_(T,T)] for _,_,a,_ in roots]
    GS=[a[np.ix_(U,U)] for _,a,_,_ in roots]
    symmetric=list(combinations_with_replacement(range(9),2))
    tensor=[(a,b) for a in range(len(T)) for b in range(16)]
    sym_actions=[];rs_actions=[]
    for v,s in zip(L,GS,strict=True):
        pp=[]
        for i,j in symmetric:
            h=np.zeros((9,9),dtype=np.int64);h[i,j]=h[j,i]=1
            h=v@h+h@v.T
            pp.append([h[a,b] for a,b in symmetric])
        sym_actions.append(columns(np.array(pp,dtype=np.int64).T))
        mat=np.kron(v,np.eye(16,dtype=np.int64))+np.kron(np.eye(9,dtype=np.int64),s)
        rs_actions.append(columns(mat))
    types={
        "rarita_full_vector_spinor":(16,[(1,T[a],U[b]) for a,b in tensor],
                                     [plus(vw[T[a]][1:],sw[U[b]][1:]) for a,b in tensor],rs_actions),
        "metric_one_missing_radical":(15,[(T[a],T[b]) for a,b in symmetric],
                                       [plus(vw[T[a]][1:],vw[T[b]][1:]) for a,b in symmetric],sym_actions),
        "metric_one_dual_null_leg":(16,[(2,a) for a in T],[vw[a][1:] for a in T],list(map(columns,L))),
    }
    sw4=[w[1:] for w in sw]
    pbw_by_weight={}
    for missing in (0,1):
        up=[hi] if missing==0 else [hi^(1<<i) for i in U]
        for i in range(17):
            bank=defaultdict(list)
            for bottom in combinations(D,i):
                m=sum(1<<j for j in bottom)
                w=tuple(sum(sw4[j][k] for j in bottom) for k in range(4))
                for a in up:
                    v=w if not missing else minus(w,sw4[(hi^a).bit_length()-1])
                    bank[v].append(m|a)
            pbw_by_weight[missing,i]=bank
    fullS=[columns(S) for _,S,_,_ in roots]
    # One highest covector is enough; it reads the unique lowest coefficient slot.
    fslots={}
    for sector,build in (("Einstein",lambda:weyl_fibre(vw,gram,roots)),
                         ("Rarita",lambda:rarita_fibre(fixture,sw,vw,roots))):
        w,_,labels=build()
        top=(4,0,0,0) if sector=="Einstein" else (3,1,1,1)
        q=[k for k,a in enumerate(w) if a[1:]==tuple(-i for i in top)]
        assert len(q)==1 and w[q[0]][0]==0
        fslots[sector]={"coefficient_slot":q[0],"transverse_basis_label":labels[q[0]],"dual_weight_doubled":top}
    return types,pbw_by_weight,fullS,fslots


def run(fixture,env):
    types,banks,S,fslots=setup(fixture)
    @lru_cache(maxsize=1<<17)
    def spin(m,k):
        return tuple(mover(m,S[k]))
    sections={}
    for sector,x in env["sections"].items():
        mu=x["coefficient_highest_weight_doubled"]
        bands={}
        for r0 in x["bands"]:
            r=r0["PBW_degree"]
            s={}
            for name,(d,labels,fields,ops) in types.items():
                required=r0[name]
                if not required:
                    continue
                xs=banks[16-d,r-d]
                pts=sorted((m,i) for i,w in enumerate(fields) for m in xs.get(minus(mu,w),()))
                bank=[]; ri={}
                for m,i in pts:
                    col=defaultdict(int)
                    for j,B in enumerate(ops):
                        for n,a in spin(m,j):
                            col[ri.setdefault((j,n,i),len(ri))]+=a
                        for k,a in B[i].items():
                            col[ri.setdefault((j,m,k),len(ri))]+=a
                    bank.append(col)
                rows=[{} for _ in ri]
                for i,X in enumerate(bank):
                    for j,c in X.items():
                        if c:rows[j][i]=c
                res={str(p):solve(rows,len(pts),p) for p in (257,509)}
                assert all(t["nullity"]==required for t in res.values()),(sector,r,name,required)
                assert res["257"]["free_columns"]==res["509"]["free_columns"]
                use=[{"PBW_Weyl_mask":pts[i][0],"external_Cartan_label":labels[pts[i][1]]}
                     for i in res["257"]["free_columns"]]
                s[name]={"before_root_columns":len(pts),"root_rows":len(rows),"literal_separating_rows":use,
                         "verified_coordinate_rank":required,"field_root_rank":{p:v["rank"] for p,v in res.items()}}
            if s:
                bands[str(r)]=s
        counts={k:sum(v.get(k,{}).get("verified_coordinate_rank",0) for v in bands.values()) for k in types}
        assert all(counts[k]==x["totals"][k] for k in types)
        sections[sector]={"passive_highest_dual_readout":fslots[sector],"bands":bands,"separating_ranks":counts}
        print(sector,counts,flush=True)
    return sections


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for key in ("clifford","envelope","output"):
        p.add_argument(key,type=Path)
    a=p.parse_args()
    f=a.clifford.read_bytes(); e=a.envelope.read_bytes()
    assert sha256(f).hexdigest()==GAMMA_PIN
    z=run(json.loads(f),json.loads(e))
    with a.output.open("x") as out:
        json.dump({"schema":"11d-frozen-divided-pair-gravity-separating-rows-v1","envelope_sha256":sha256(e).hexdigest(),
                   "sections":z,"curvature_operator_on_all_source_inputs_run":False},out,indent=2,sort_keys=True)
        out.write("\n")
