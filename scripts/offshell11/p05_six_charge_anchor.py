"""Recover the metric insertion from the ordinary unit gauge scalar without the tilted arrow."""
import json,sympy as s,numpy as np
from itertools import combinations
from p05_six_hyper_slice import ROOT,join,sparse,zero
d=json.loads((ROOT/'docs/11d-offshell-work/P05/six-hyper-slice-20261202.json').read_text())
p=ROOT/'results/physical_null_susy_closure_v1/device_report.json.bin'
from hashlib import sha256
assert sha256(p.read_bytes()).hexdigest()=='69891cf1e52815a03b0140617985204440de16c8b6acbf8e1d6a9b8b774482a6'
maps=np.memmap(p,dtype='<i4',offset=8,mode='r',shape=(2,32,128,128))
E=[{int(i):int(v) for i,v in col} for col in d['charge_basis']]
B,F=[[sparse(sum(w*m[i] for i,w in q.items()))/den for q in E[:4]] for m,den in zip(maps,[1,6])]
I=s.I
v=lambda i:s.eye(11)[:,i]
z=v(5)+I*v(6);w=v(9)-I*v(10);j=v(7)-I*v(8)
metric=[(a,a) for a in range(2,10)]+list(combinations(range(2,11),2))
def h(x):return s.Matrix([x[a]*x[b] for a,b in metric]+[0]*84)
def a(x,y,z):
 m=join([x,y,z]);return s.Matrix([0]*44+[m[list(t),:].det() for t in combinations(range(2,11),3)])
H=h(z);b7=a(v(7),z,w);b8=a(v(8),z,w)
E0=(B[0]-I*B[3])/16;E1=(B[1]+I*B[2])/16
G0=(F[0]-I*F[3])/16;G1=(F[1]+I*F[2])/16
A=a(z,j,w)
assert zero(A+b7-I*b8)
def lower(x):return (E1*(G0*x)).applyfunc(s.expand)
def swapped(x):return (E0*(G1*x)).applyfunc(s.expand)
assert zero(8*lower(b7)-H) and zero(8*lower(b8)-I*H)
assert zero(4*lower(A)+H)
assert zero(8*swapped(b7)+H) and not zero(8*swapped(b7)-H)
assert sum(bool(x) for x in H)==3
print(json.dumps(dict(schema="p05-omega-slice-charge-anchor-v1",
    ordinary_payload=sha256(p.read_bytes()).hexdigest(),normalization="BF, six_FB / 6",
    momentum="(1,1,0,...,0)",charge_operators=["D1=(Q0-iQ3)/16","D2=(Q1+iQ2)/16"],
    exact_identities=["8 D2 D1 b7 = H","8 D2 D1 b8 = i H","4 D2 D1 A = -H"],
    order_mutation="8 D1 D2 b7 = -H",tested_boson_rows=128,
    scope="ordinary physical wave quotient; no use of Q4, transverse derivative or candidate mixing coefficient"),indent=2))
