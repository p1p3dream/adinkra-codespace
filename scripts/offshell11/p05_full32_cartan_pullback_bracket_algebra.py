"""Check the signs of the pullback charge and pair identities in the free operator algebra."""
from collections import Counter
import json

def normal(word):
    a=list(word); s=1
    for n in range(len(a)):
        for j in range(len(a)-1):
            if a[j]=='d' and a[j+1] in ('Ri','Rj','qi','qj'):
                a[j:j+2]=[a[j+1],'d']; s=-s
    if any(t==('d','d') for t in zip(a,a[1:])):return (),0
    return tuple(a),s

def add(*terms):
    z=Counter()
    for c,p in terms:
        for w,v in p.items(): z[w]+=c*v
    return {w:v for w,v in z.items() if v}

def mat(name):return {(name,):1}

def mul(a,b):
    z=Counter()
    for x,c in a.items():
        for y,e in b.items():
            w,s=normal(x+y); z[w]+=s*c*e
    return {w:v for w,v in z.items() if v}

def comm(a,b,s):return add((1,mul(a,b)),(s,mul(b,a)))

d,Ri,Rj,qi,qj,Hi,Hj,G=map(mat,'d Ri Rj qi qj Hi Hj G'.split())
Ui=comm(d,Hi,-1); Uj=comm(d,Hj,-1)
# Ambient correction of the bracket after removing the strict translation on A.
D=add((-1,mul(Ri,Uj)),(-1,mul(Rj,Ui)),(-1,mul(Ui,qj)),(-1,mul(Uj,qi)))
T=add((-1,mul(Ri,Hj)),(-1,mul(Rj,Hi)),(1,mul(Hi,qj)),(1,mul(Hj,qi)))
pair=add((-1,T),(1,comm(d,G,-1)))
assert not comm(d,Ui,1)
assert comm(d,pair,1)==D
print(json.dumps({'individual_correction_anticommutes_with_d':True,
 'pair_ambient_component_equals_dK_plus_Kd':True,
 'assumptions':['d squared is zero','old and relative charges anticommute with their differentials'],
 'scope':'Formal operator identities; not a fresh test of numerical H/G or of Lorentz covariance.'},indent=2))
