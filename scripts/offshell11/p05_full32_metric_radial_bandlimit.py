"""Restrict the saved radial functional to full-source spin Fourier bounds."""
from fractions import Fraction as Q
from math import comb
import json
from pathlib import Path

base=Path(__file__).resolve().parents[2]/'docs/11d-offshell-work/P05'
rule=json.loads((base/'p05_full32_metric_radial_projector-20261203.json').read_text())
B=[(i,j) for j in range(4) for i in range(7-2*j) if i+2*j>=4]
assert len(B)==10
def coord(t,h):
    x,y=[(1-a*a)/(1+a*a) for a in map(Q,(t,h))]
    return 1+x*y,(x+y)**2
def ev(t,h):
    p,q=coord(t,h)
    return [p**i*q**j for i,j in B]
nodes=rule['nodes_half_angle_tangents']; weights=list(map(Q,rule['weights']))
target=[sum(w*z for w,z in zip(weights,col)) for col in zip(*(ev(*n) for n in nodes))]
# The identity value and Casimir are already known; prioritize the simple quarter turn.
r0=ev(0,0)
r1=[Q(18*i*2**max(i-1,0)*4**j+72*j*2**i*4**max(j-1,0)) for i,j in B]
piv={};rows=[];keep=[]
for label,row in [('identity',r0),('first_C',r1),(['1','0'],ev(1,0))]+[(n,ev(*n)) for n in nodes]:
    row=list(map(Q,row));r=row[:]
    for idx,e in sorted(piv.items()):
        a=r[idx]; r=[c-a*d for c,d in zip(r,e)]
    k=next((k for k,a in enumerate(r) if a),None)
    if k is None:continue
    piv[k]=[c/r[k] for c in r]; keep.append(label);rows.append(row)
    if len(rows)==len(B):break
n=len(B); assert len(rows)==n
M=[list(col)+[t] for col,t in zip(zip(*rows),target)]
for i in range(n):
    k=next(k for k in range(i,n) if M[k][i])
    M[i],M[k]=M[k],M[i]; a=M[i][i];M[i]=[c/a for c in M[i]]
    for k in range(n):
        if k!=i and M[k][i]:
            a=M[k][i]; M[k]=[c-a*d for c,d in zip(M[k],M[i])]
w=[row[-1] for row in M]
assert [sum(a*b for a,b in zip(w,col)) for col in zip(*rows)]==target
assert all(x.denominator%65521 for x in w)
def mod(x): return x.numerator*pow(x.denominator,-1,65521)%65521
print(json.dumps({'basis':B,'observations':keep,'weights':[str(a) for a in w],
    'weights_mod65521':[mod(a) for a in w],'known_partial_mod65521':mod(31290*w[0]+42820*w[1]),
    'physical_nonidentity_overlaps_computed':0},indent=2))
