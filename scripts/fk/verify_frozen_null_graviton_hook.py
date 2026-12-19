#!/usr/bin/env python3
"""Exact full and routed hook response of the normalized physical null metric."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from math import lcm
import json
from pathlib import Path

import numpy as np

from evaluate_frozen_null_next_frame_potentials import action
from probe_frozen_null_next_frame_hook import load_rows
from verify_descendant_prolongation_certificate import sha
from verify_frozen_physical_A3_socle_head import paths
from verify_frozen_physical_post_hook_comparison import pullback,rotation,verify_bracket
from verify_typed_metric_reduced_null_physical_lift import check,metric_source


def apply_active(f,d):
    dst,pr,pi=action((d,))
    z=f[dst]
    a,b=z.T
    x,y=pr[dst],pi[dst]
    return np.stack((a*x-b*y,a*y+b*x),axis=-1)


def contract(rows,field,labels):
    n=len(labels)
    mx=int(np.abs(field).max())
    acted=np.array([[apply_active(f,d) for f in field] for d in range(16)])
    result=[]
    for r in rows:
        out=np.zeros((256,2),dtype=np.int64)
        bound=0
        for k,c in r.items():
            d,h=divmod(k,n)
            assert d<16 and type(c)==int
            bound+=abs(c)*mx
            assert bound<2**63
            out+=c*acted[d,h]
        result.append(out)
    return np.array(result)


def routed_response(row,field):
    den=lcm(*(x.denominator for r in row.values() for x in r))
    ans=np.zeros((256,2),dtype=np.int64)
    bound=0
    for (d,h,v),(re,im) in row.items():
        if d>=16 or (v,h) not in field:
            continue
        a,b=map(int,(den*re,den*im))
        src=apply_active(field[v,h],d)
        bound+=(abs(a)+abs(b))*int(np.abs(src).max())
        assert bound<2**63
        ans[:,0]+=a*src[:,0]-b*src[:,1]
        ans[:,1]+=b*src[:,0]+a*src[:,1]
    return ans,den


def metric_head(root):
    g=root/"physical-dual-typed-first-local-gauge-20261119"
    df=paths(root)
    df["highest"]=g/"highest-post-hook-matched-lower-20261119.json"
    df["vector_saturation"]=g/"frozen-physical-high-radical-vector-saturation-20261119-v2.json"
    d={k:json.loads(v.read_bytes()) for k,v in df.items()}
    assert d["seed"]["input_sha256"]=={df[k].name:sha(df[k]) for k in ("descendant","clifford","physical")}
    assert d["verified"]["physical_ranks_h_A_psi_and_joint_boson"]==[44,84,128,128]
    cl=d["clifford"]
    assert d["vector_saturation"]["lower_and_global_operands"]["exact_next_lower_kernel_dimension"]==0
    args=(d["descendant"],cl,d["physical"],d["seed"])
    metric=check(*args,d["geometry"])
    _,_,src=metric_source(*args)
    sf,L,rows,_=load_rows(root)
    ii={(v,s):j for j,(v,s,_,_) in enumerate(L)}
    C={t:(s,c) for s,(t,c) in enumerate(cl["C_inverse_columns"])}
    den=2*lcm(*(x.denominator for r in src for v in r.values() for x in v))
    bank=np.zeros((len(L),256,2),dtype=np.int64)
    for m,r in enumerate(src):
        for k,z in r.items():
            v,s=divmod(k,32)
            s,c=C[s]
            bank[ii[v+1,s],m]=[int(den*x*c/2) for x in z]
    phys={}
    for j,(v,s,t,c) in enumerate(L):
        phys[v,s]=2*bank[j]
        for axis in (0,1):
            phys.setdefault((axis,t),np.zeros((256,2),dtype=np.int64))
            phys[axis,t]+=c*bank[j]
    assert not any(f.any() for (v,_),f in phys.items() if v in (0,1))
    return df,d,cl,metric,sf,L,rows,bank,phys,den


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    df,d,cl,metric,sf,L,rows,bank,phys,den=metric_head(a.results)
    responses=contract(rows,bank,L)
    results=[]
    for degree,block in ((2,responses[:605]),(5,responses[605:])):
        nz=np.any(block,axis=-1)
        row={"degree":degree,"coefficient_cells":nz.size,"nonzero_cells":int(nz.sum())}
        if nz.any():
            q,m=map(int,np.argwhere(nz)[0])
            row.update(row=q,fock_state=m,scaled_dictionary_witness_Qi=[str(Q(int(x),den)) for x in block[q,m]])
        results.append(row)
    rotout=[]
    t=json.loads(sf["gamma"].read_bytes())
    for mode in ("identity","reverse","swap"):
        rot=rotation(cl["gamma_columns"],mode)
        p=verify_bracket(rot,cl,t["translation_i_coefficients"])
        r={"momentum":p,"rows":[]}
        for x in d["highest"]["rows"]:
            assert x["checked_dual_to_primal_pullback_cells"]==11264
            vals,dn=routed_response(pullback(x,rot),phys)
            nz=np.flatnonzero(np.any(vals,axis=-1))
            r["rows"].append({"degree":x["degree"],"nonzero_cells":len(nz),
                              "first":([] if not len(nz) else [int(nz[0]),
                                    *[str(Q(int(z),dn*den)) for z in vals[nz[0]]]])})
        rotout.append(r)
    out={"schema":"11d-frozen-null-normalized-graviton-hooks-v1",
         "input_sha256":{k:sha(v) for k,v in {**df,**sf}.items()},
         "literal_normalized_metric":metric,
         "full_hooks_on_the_free_normalized_metric_lift":results,
         "actual_routed_highest_rows_under_exact_spin_rotation":rotout,
         "scope":"Normalized graviton on its top exterior radical H_-1 lift; candidate response only until combined with the representation and higher-head reduction."}
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps({k:v for k,v in out.items() if k not in ("schema","input_sha256")}))


if __name__=="__main__":
    main()
