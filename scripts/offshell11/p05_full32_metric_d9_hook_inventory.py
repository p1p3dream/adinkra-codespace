#!/usr/bin/env python3
"""Copy-complete traceless hook D9 inventory and joined-dual handoff."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement
from pathlib import Path
from time import monotonic
import json
import numpy as np

import p05_full32_metric_d9_join_collocation as L
from p05_full32_metric_d9_cubic_complete import M,B

F=L.T.F
D,V=L.D,L.V
SHAPE=(2,1,0,0,0)


def char_ext(w,k):
    return Counter(tuple(map(sum,zip(*p))) for p in combinations(w,k))


def arr(w,n=10):
    q=np.zeros((n,)*5,dtype=np.int64)
    for v,m in w.items():
        assert all((i+n-1)%2==0 for i in v)
        k=tuple((i+n-1)//2 for i in v)
        assert all(0<=i<n for i in k)
        q[k]=m
    return q


def inventory(words):
    s=Counter(F.SIGNS);v=Counter(B.VK)
    s2,s3=(F.symmetric(F.SIGNS,i) for i in (2,3))
    r2=F.subtract(s2,v)
    r3=F.subtract(s3,F.tensor(v,s))
    tensor=F.tensor(v,char_ext(B.VK,2))
    hook=F.subtract(F.subtract(tensor,char_ext(B.VK,3)),v)
    assert sum(hook.values())==429
    tail=[]
    for j,r in enumerate((Counter({(0,)*5:1}),s,r2,r3)):
        tail.append(F.mult(F.mul(F.exterior(F.SIGNS,12-j),r,j),SHAPE))
    assert tail[-1]==47 and tail[2]-tail[1]+tail[0]==14
    pa=arr(F.tensor(r3,hook));raw=arr(F.tensor(s3,tensor))
    e=F.exterior(F.SIGNS,9)
    plan=[]
    M.patch_weights()
    f=M.Frame()
    ps=M.packets(f,words)
    for H in combinations_with_replacement(range(7,0,-2),5):
        right=M.half_mult(pa,H)
        if not right:continue
        left=M.half_mult(e,H)
        if not left:continue
        H0=tuple(Q(a,2) for a in H)
        pre=V.estimate(H0,ps)
        ec=F.coefficient(e,H)
        rc=F.coefficient(raw,H)
        plan.append(dict(highest_doubled=H,left=left,right=right,
            ids=[[i,j] for i in range(left) for j in range(right)],exterior_slice=ec,
            right_ambient_slice=rc,hook_pure_right_slice=F.coefficient(pa,H),preflight=pre,
            estimate=pre[0]*ec,ordinary_highest_cap=13000,
            ordinary_highest_eligible=max(ec,rc)<=13000))
    assert sum(len(t["ids"]) for t in plan)==47
    plan.sort(key=lambda a:(not a["ordinary_highest_eligible"],a["estimate"],a["highest_doubled"]))
    return dict(hook_dimension=sum(hook.values()),koszul_tail=tail,domain=47,kernel=14,image=33,
                pure_spinor_cubic_dimension=sum(r3.values()),packets=len(ps),blocks=plan)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("joined",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args();t=monotonic()
    r=L.L.load(args.joined)
    assert r["joined"]==L.JOIN and r["dual"]["kills_all23"]
    root,j,c,words,rows,Y,lift,manifest,_=L.getdata()
    words+= [tuple(z["word"]) for z in r["rows"]]
    terms=r["dual"]["terms"]
    inv=inventory(words)
    res=dict(schema="p05-d9-traceless-hook-copy-complete-inventory-v1",
             joined_parent=V.L.digest(args.joined),rows=len(words),
             literal_stripped_words=words,dual_terms=terms,
             dual_support_words=[words[z["row"]] for z in terms],
             normalized_source_value=r["dual"]["source_value"],
             no_new_source_or_hook_reads=True,**inv)
    res["seconds"]=monotonic()-t
    args.output.write_text(json.dumps(res,indent=2)+"\n")
    print(json.dumps(dict(domain=inv["domain"],image=inv["image"],tail=inv["koszul_tail"],
                          blocks=len(inv["blocks"]),lowest=inv["blocks"][:3]),indent=2))


if __name__=="__main__":
    main()
