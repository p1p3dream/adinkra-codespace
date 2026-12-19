"""Reconstruct the projected scalar from seven mixed switch sectors and the axis."""
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import json

base=Path(__file__).resolve().parents[2]/'docs/11d-offshell-work/P05'
ref=json.loads((base/'p05_full32_metric_radial_bandlimit-20261203.json').read_text())
basis=ref['basis']
keys=[(0,0),(1,0),(2,0),(1,1),(2,1),(3,1),(2,2),(3,2),(4,2),(3,3)]
def coeff(i,j,a,b):
    k=6-i-2*j
    # Coefficients of 2^(i+2j)(1+TH)^i(1-TH)^(2j)(1+T)^k(1+H)^k
    return 2**(i+2*j)*sum(
        (-1)**d*comb(i,c)*comb(2*j,d)*comb(k,a-c-d)*comb(k,b-c-d)
        for c in range(i+1) for d in range(2*j+1) if 0<=a-c-d<=k and 0<=b-c-d<=k)
def node_read(n,i,j):
    if n=='identity':return 2**(i+2*j)
    if n=='first_C':return (9*i+18*j)*2**(i+2*j)
    t,h=map(Q,n); T,H=t*t,h*h
    den=(1+T)*(1+H)
    return (2*(1+T*H)/den)**i*(4*(1-T*H)**2/den**2)**j
target=[sum(Q(w)*node_read(n,i,j) for n,w in zip(ref['observations'],ref['weights'])) for i,j in basis]
M=[[Q(coeff(i,j,a,b)) for a,b in keys]+[z] for (i,j),z in zip(basis,target)]
for i in range(10):
    j=next(j for j in range(i,10) if M[j][i]); M[j],M[i]=M[i],M[j]
    c=M[i][i]; M[i]=[v/c for v in M[i]]
    for j in range(10):
        if i!=j:
            c=M[j][i]; M[j]=[v-c*u for v,u in zip(M[j],M[i])]
weights=[row[-1] for row in M]
for (i,j),z in zip(basis,target):
    assert sum(w*coeff(i,j,a,b) for w,(a,b) in zip(weights,keys))==z
    for a in range(7):
        for b in range(7):
            assert coeff(i,j,a,b)==coeff(i,j,b,a)==coeff(i,j,6-a,6-b)
            if abs(a-b)>2: assert coeff(i,j,a,b)==0
prime=65521
wm=[w.numerator*pow(w.denominator,-1,prime)%prime for w in weights]
print(json.dumps({'normalized_numerator':'(1+t^2)^6(1+h^2)^6 f(t,h)',
 'exponents_in_t2_h2':keys,'rational_weights':list(map(str,weights)),'weights_mod65521':wm,
 'known_axis_coefficients_mod65521':[31290,37380,58116],
 'axis_contribution_mod65521':sum(a*b for a,b in zip(wm,(31290,37380,58116)))%prime,
 'physical_mixed_coefficients_evaluated_by_this_rule':0},indent=2))
