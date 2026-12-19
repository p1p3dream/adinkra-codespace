"""Certify a fixed rank-ten tensor minor throughout each of two detector-root boxes."""
import json
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import numpy as np
import sympy as s

ROOT=Path(__file__).resolve().parents[2]/'docs/11d-offshell-work/P05'
def load(name):
    return json.loads((ROOT/(name+'-20261202.json')).read_bytes())
def n1(x):
    a,b=x.as_real_imag()
    return abs(a)+abs(b)
def norm(M):
    return max(sum(n1(M[i,j]) for j in range(M.cols)) for i in range(M.rows))
def test(mixed):
    q=('p05_doublet_carrier_spin4_complement_rank2_witness_seed' if mixed else 'six-rank-two-box')
    z=load(q)
    if mixed:
        rec=load('p05_doublet_carrier_spin4_complement_rank2_witness')
        assert sha256((ROOT/(q+'-20261202.json')).read_bytes()).hexdigest()==rec['rational_seed_sha256']
        x=[s.Rational(n,z['center_denominator']) for n in z['center_numerators']]
        u=s.diag(*([s.I,s.I,1,1]*3))*s.Matrix(12,2,x[:24]);sg=s.diag(1,-1)
        rows=[28,29,14,24,19,23,18,15,25,27];cols=[24,27,14,26,19,23,18,25,15,16]
    else:
        assert sha256((ROOT/(q+'-20261202.json')).read_bytes()).hexdigest()=='a92b3701eda8aa65c8a562e99c4b6537150dd860d55b4c75d337c920bbf7609e'
        x=[s.Rational(n,z['center_den']) for n in z['center_num']]
        u=s.Matrix(12,2,[a+s.I*b for a,b in zip(x[:24],x[24:48])]);sg=s.eye(2)
        rows=[24,27,14,21,28,23,15,20,16,29];cols=[24,27,14,26,21,23,15,20,16,19]
    U=s.zeros(20,2);U[2:14,:]=u;U[14:18,:]=u[:4,:]
    H=(U*sg*U.conjugate().T).applyfunc(s.expand)
    j=load('p05_doublet_carrier_spin4_complement_joint_transfer')
    name='p05_doublet_carrier_spin4_complement_joint_transfer_matrix'
    raw=(ROOT/(name+'-20261202.json')).read_bytes()
    assert sha256(raw).hexdigest()==j['witness_matrix_sha256']
    d=json.loads(raw); b=d['blocks']['1,3'];sel=d['selected_high_rows']
    M=s.zeros(10);coef=s.zeros(10);parse=lru_cache(None)(s.sympify)
    for i,k,t in b['base']:
        if i in rows and k in cols:M[rows.index(i),cols.index(k)]=parse(t)
    for a,h,t in b['transfer']:
        i,k=divmod(a,len(b['adapted_indices']))
        if i not in rows or k not in cols:continue
        h=sel[h];assert h>=288 # no dependence on either allowed chiral block
        if h<296:continue # the two forbidden blocks are required zero
        v,w=divmod(h-296,20)
        assert 2<=v<18 and 2<=w<18 # independent even of off-visible extensions
        i,k=rows.index(i),cols.index(k);coef[i,k]+=n1(parse(t))
        M[i,k]+=parse(t)*H[v,w]
    M=M.applyfunc(s.expand)
    # Numerical inverse only proposes a Gaussian-rational preconditioner.
    N=np.linalg.inv(np.array(M.tolist(),dtype=complex));m=10**10
    B=s.Matrix(10,10,[s.Rational(round(z.real*m),m)+s.I*s.Rational(round(z.imag*m),m) for z in N.flat])
    radius=s.Rational(z['radius']);delta=2*radius
    hbound=2*(2*max(map(n1,u))*delta+delta**2)
    bound=norm(s.eye(10)-B*M)+norm(B)*norm(coef)*hbound
    assert bound<s.Rational(1,1000)
    print('mixed' if mixed else 'positive','tensor (1,3): fixed 10x10 minor invertible; upper bound',float(bound))
if __name__=='__main__':
    for mixed in (False,True):test(mixed)
