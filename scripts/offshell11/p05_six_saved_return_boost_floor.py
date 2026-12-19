"""Lower bound from second-factor return rows and one external boost."""
import json
from functools import lru_cache
from hashlib import sha256
import numpy as np
from p05_doublet_uncontracted_euler_first_bracket import Data, Lift, root, s, simp
from p05_doublet_dirac_quadratic_ward import form_euler
from p05_doublet_gauge_spin32 import EXT, lex_weight, Fiber
from p05_six_silent_one_form_exact import piv
from p05_six_full_signed_clifford_embedding import reduce_matrix, echelon

def main():
    p,j=65521,24297
    assert (j*j+1)%p==0
    src=(root()/'p05_doublet_uncontracted_euler_dual_full-20261202.json').read_bytes()
    assert sha256(src).hexdigest()=='8071cd4ba4cfba75c8f0ae0cc0710e98ebe80a79d2f51b4c298908305bdcdf48'
    @lru_cache(None)
    def red(v):
        a,b=s.sympify(v).as_real_imag()
        mod=lambda x:int(x.p)*pow(int(x.q),-1,p)%p
        return (mod(a)+j*mod(b))%p
    C=np.zeros((8*278,8*32),dtype=np.int64)
    for i,k,r,c,w in json.loads(src)['result']['witness']['entries']:
        C[i*278+r,k*32+c]=red(w); C[k*278+r,i*32+c]=-red(w)
    d=Data(); gb,_,_=d.gauge_coefficients()
    rb,_=Fiber.time_section(d.B,gb[0],d.b0)
    B=rb[:,piv(rb)]
    _,kp,_,_=form_euler(d)
    A=Lift(simp(kp[0,0]*B[14:,12:]))
    assert A.rr==list(range(12,44))
    L=reduce_matrix(A.inv,p,j) # actual nonzero columns 12:44
    ts=[t for t in EXT[3] if lex_weight(t,d)==1]
    assert len(ts)==44 and all((0 in t)==(n<12) for n,t in enumerate(ts))
    J=np.zeros((44,44),dtype=np.int64)
    for n,t in enumerate(ts):
        for a,b in [(0,1),(1,0)]:
            if a in t and b not in t:
                nt=tuple(b if x==a else x for x in t)
                J[ts.index(tuple(sorted(nt))),n]=(-1)**sum(x>y for z,x in enumerate(nt) for y in nt[z+1:])
    # Charge boosts preserve the eight charges. Their tensor action on a
    # time-only form stays in the chart kernel, so only the dual form action
    # contributes on these 96 test columns, independent of spin normalization.
    Lift(d.E).coordinates(d.g[0]*d.g[1]*d.E)
    m=L@(-J.T[12:,:12])%p
    new=C@np.kron(np.eye(8,dtype=np.int64),m)%p
    r0=len(echelon(C,p)[1]); r1=len(echelon(new,p)[1])
    assert (r0,r1)==(232,80)
    print(f"Saved-row rank lower bound: {r0}; additional boosted rows: {r1}; total floor: {r0+r1}.")
if __name__=='__main__':main()
