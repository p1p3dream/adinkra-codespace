#!/usr/bin/env python3
"""Independent exact rank bounds for the frozen P04 X/Y commutant."""

import hashlib
import json
from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path

from certify_charge_channel_basis import permutation, product

ROOT=Path(__file__).resolve().parents[2]
D=ROOT/"results/direct_splitting_p04_form11_two_arrow_commutant_20261101"


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


p=D/"linear_rank_v1.json";assert sha(p)=="ad4376da0ea21ed9cbd73d585643cf2fed59767b25a8f82fa69dfd805e1d0ac0"
producer=json.loads(p.read_text());assert producer["passed"]
gamma_path=ROOT/json.loads((ROOT/"results/direct_splitting_p04_repeated_form_projector_20261101/receipt.json").read_text())["gamma_source"]
raw=gamma_path.read_bytes();offset=8+2*1024*8
gamma=[permutation(raw[offset+1024*i:offset+1024*(i+1)]) for i in range(11)]
charge=permutation(raw[offset+11*1024:offset+12*1024])
solution=json.loads((ROOT/"results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json").read_text())
A=[[Q(x) for x in row] for row in next(b for b in solution["per_irrep"] if b["irrep"]=="form1")["coefficient_matrix"]]
eta=[-1]+[1]*10
identity=(Q(1),Q(1),Q(1),Q(0),Q(0),Q(1))
old_trace=(Q(1),Q(0),Q(1,11),Q(-1,11),Q(-10,11),Q(10,11))


def add(d,k,v):
    z=d.get(k,0)+v
    if z:d[k]=z
    else:d.pop(k,None)


def trace(v,s):
    mid,a=gamma[v][s];out={}
    for u in range(11):
        t,b=gamma[u][mid]
        add(out,(u,t),Q(eta[u]*a*b,11))
    return out


def xmap(v,s):
    out={};beta,a=charge[s]
    add(out,(0,v,beta),eta[v]*a)
    for j in range(11):
        if j==v:continue
        beta,a=product(charge,product(gamma[v],gamma[j]))[s]
        add(out,(1,j,beta),a)
    return out


def rank(rows):
    a=[[Q(x) for x in row] for row in rows]
    if not a:return 0
    r=0
    for c in range(len(a[0])):
        k=next((i for i in range(r,len(a)) if a[i][c]),None)
        if k is None:continue
        a[r],a[k]=a[k],a[r];q=a[r][c]
        for i in range(r+1,len(a)):
            if a[i][c]:
                z=a[i][c]/q
                a[i]=[x-z*y for x,y in zip(a[i],a[r])]
        r+=1
        if r==len(a):break
    return r


x_saved=[[Q(x) for x in v["row"]] for v in producer["X_independent_rows"]]
y_saved=[[Q(x) for x in v["row"]] for v in producer["Y_new_independent_rows"]]
assert rank(x_saved)==4
assert rank(x_saved+y_saved)==5
assert all(sum(a*b for a,b in zip(row,identity))==0 for row in x_saved+y_saved)
assert all(sum(a*b for a,b in zip(row,old_trace))==0 for row in x_saved)
assert any(sum(a*b for a,b in zip(row,old_trace)) for row in y_saved)

x_count=0;y_count=0
saved_x={(tuple(v["input"]),tuple(v["output"])):[Q(x) for x in v["row"]] for v in producer["X_independent_rows"]}
saved_y={(tuple(v["input"]),tuple(v["output"])):[Q(x) for x in v["row"]] for v in producer["Y_new_independent_rows"]}
for v in range(11):
    for s in range(32):
        base=xmap(v,s);tr={}
        for (u,t),a in trace(v,s).items():
            for key,b in xmap(u,t).items():add(tr,key,a*b)
        for j in range(11):
            for beta in range(32):
                for output in (0,1):
                    x0=base.get((0,j,beta),0);x1=base.get((1,j,beta),0)
                    t=tr.get((output,j,beta),0);b=base.get((output,j,beta),0)
                    row=[-t,t-b,Q(0),Q(0),Q(0),Q(0)]
                    row[2+2*output]=x0;row[3+2*output]=x1
                    if any(row):
                        x_count+=1
                        assert sum(a*b for a,b in zip(row,identity))==0
                        assert sum(a*b for a,b in zip(row,old_trace))==0
                        key=((v,s),(output,j,beta))
                        if key in saved_x:assert row==saved_x[key]
assert x_count==producer["X_nonzero_equations"]==7744

orders=list(permutations("Apu"))
def ymap(copy,j,alpha):
    out={}
    for u in range(11):
        words={"A":gamma[j],"p":gamma[0],"u":gamma[u]}
        actions=[]
        for order in orders:
            action=[(i,1) for i in range(32)]
            for label in order:action=product(action,words[label])
            actions.append(action)
        for s in range(32):
            z=0
            for coefficient,act in zip(A[copy],actions):
                t,sgn=act[alpha]
                if t==s:z+=coefficient*eta[u]*eta[j]*sgn
            if z:out[(u,s)]=z
    return out

for j in range(11):
    for alpha in range(32):
        ys=[ymap(copy,j,alpha) for copy in (0,1)]
        ps=[]
        for image in ys:
            out={}
            for key,a in image.items():
                for target,b in trace(*key).items():add(out,target,a*b)
            ps.append(out)
        for copy in (0,1):
            for cell in set(ys[0])|set(ys[1])|set(ps[copy]):
                y=ys[copy].get(cell,0);z=ps[copy].get(cell,0)
                row=[z,y-z,Q(0),Q(0),Q(0),Q(0)]
                row[2+copy]-=ys[0].get(cell,0)
                row[4+copy]-=ys[1].get(cell,0)
                if any(row):
                    y_count+=1
                    assert sum(a*b for a,b in zip(row,identity))==0
                    key=((copy,j,alpha),cell)
                    if key in saved_y:assert row==saved_y[key]
assert y_count==producer["Y_nonzero_equations"]==7744
result={
    "schema":"direct-p04-form11-linear-rank-independent-v1","passed":True,
    "scope":"All 7,744 X equations annihilate independent identity and gamma-trace kernel vectors, while four saved X rows have exact rank four. All 7,744 Y first-jet equations annihilate identity, while one independently matched Y row raises rank to five and kills the gamma-trace direction. Thus the frozen six-variable degree0/1 commutant is scalar. Positive-degree projector jets cannot enter the order-one Y return arrow because Y itself starts at degree one. No enlarged return-arrow or gauge-closure conclusion.",
    "X_equations_checked":x_count,"Y_equations_checked":y_count,
    "X_rank":4,"XY_rank":5,"kernel_vector":[str(x) for x in identity],
    "producer_sha256":sha(p),"two_arrow_independent_sha256":sha(D/"independent_v1.json"),
}
out=D/"linear_rank_independent_v1.json"
out.write_text(json.dumps(result,sort_keys=True,separators=(",",":"))+"\n")
print(out,sha(out))
