#!/usr/bin/env python3
"""Verify that the first spacelike Rarita covector spans the full curl quotient."""
from argparse import ArgumentParser
from fractions import Fraction
import json
from pathlib import Path
import numpy as np

from replay_ordinary_null_weyl_dependencies import P,sha


def main():
    a=ArgumentParser(description=__doc__)
    a.add_argument("fixture",type=Path)
    a.add_argument("out",type=Path)
    p=a.parse_args()
    f=json.loads(p.fixture.read_text())
    assert f["schema"]=="11d-ordinary-spacelike-first-Rarita-probe-coordinates-v1"
    assert f["reference_cartesian_covector"]==[0,-1]+[0]*9 and f["probe_vector_axis"]==10
    assert f["probe_spinor_weight_ordinal"]==0 and f["Gamma1_maps_test_covector_to_opposite_B5_boost_block"]
    q=P[0]
    axes=[0]+list(range(2,11));sig=[-1]+[1]*10
    g=[[(int(j),int(s)) for j,s in row] for row in f["gamma_columns"]]
    assert [len(x) for x in g]==[32]*11
    for k in range(11):
        assert {j for j,_ in g[k]}==set(range(32))
        for j,(i,x) in enumerate(g[k]):assert g[k][i]==(j,x*sig[k]) and abs(x)==1
    for a in range(11):
        for b in range(a):
            for i in range(32):
                j,x=g[a][i]; k,y=g[b][i]
                u,n=g[b][j];v,m=g[a][k]
                assert u==v and x*n==-y*m
    generators=[]
    for ai,bi in zip(range(9),range(1,10)):
        a,b=axes[ai],axes[bi]
        col=[(g[a][g[b][j][0]][0],g[a][g[b][j][0]][1]*g[b][j][1]) for j in range(32)]
        generators.append((ai,bi,2*sig[a],2*sig[b],np.array([j for j,_ in col]),np.array([s for _,s in col])))
    seed=np.zeros((10,32,2),dtype=np.int64)
    for j,z in enumerate(f["spinor_covector_in_Majorana"]):
        r,i=Fraction(*z[:2]),Fraction(*z[2:])
        seed[9,j]=(r.numerator*pow(r.denominator,-1,q)%q,i.numerator*pow(i.denominator,-1,q)%q)
    piv={};queue=[]
    def insert(v):
        z=v.reshape(320,2).copy()%q
        for j in range(320):
            a,b=map(int,z[j])
            if not(a or b):continue
            if j not in piv:
                k=pow((a*a+b*b)%q,-1,q)
                r,i=z.T.copy()
                z[:,0]=((r*a+i*b)%q)*k%q
                z[:,1]=((i*a-r*b)%q)*k%q
                piv[j]=z;queue.append(z)
                return
            r,i=piv[j].T
            z[j:,0]=(z[j:,0]-a*r[j:]+b*i[j:])%q
            z[j:,1]=(z[j:,1]-a*i[j:]-b*r[j:])%q
    insert(seed)
    for row in queue:
        if len(queue)==320:break
        r=row.reshape(10,32,2)
        for a,b,s,t,j,w in generators:
            # Apply twice the infinitesimal vector action and the
            # Clifford product together, on the covector side.
            z=r[:,j,:]*w[None,:,None]
            z[a]-=s*r[b]
            z[b]+=t*r[a]
            insert(z)
    assert len(piv)==320
    out={"schema":"11d-spacelike-Rarita-covector-span-v1","prime":q,"exact_rank":320,
         "vector_spinor_quotient_dimension":320,"generators":9,
         "pivot_ordinals":list(piv),"fixture_sha256":sha(p.fixture),
         "scope":"At p=-e^1 the curl quotient has ten transverse vector slots. The actual e10 times B5 spinor coordinate 0 covector generates the entire dual under the spacelike stabilizer."}
    with p.out.open("x") as s:json.dump(out,s,indent=2,sort_keys=True);s.write("\n")
    print("Spacelike Rarita quotient span 320 from the first literal covector.")


if __name__=="__main__":
    main()
