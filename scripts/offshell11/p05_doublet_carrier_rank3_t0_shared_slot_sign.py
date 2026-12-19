"""Positive product-form certificate for the shared two-zero-core vanishing-slot chart."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import bind, entries, mf
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import s
from p05_six_silent_one_form_exact import dm


def pd(A):
    assert A==da(A)
    d=[]
    for k in range(1,A.shape[0]+1):
        u=A.extract(list(range(k)),list(range(k))).det()
        assert not u.y and u.x>0
        d.append(str(A.domain.to_sympy(u)))
    return d


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    r,h=read('p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json',
              '5fc1aac3b3b4955a564d1d19f5376d439b73bed8ab7281f04026440a8c8ac59e')
    _,oh=read('p05_doublet_carrier_rank3_t0_vanishing_slot-20261202.json',
               'cf26568ec55c23025205389af6c6f61d9825776c769a95e3abd8481410bcae35')
    G=mf(16,16,r['coframe_inverse'])
    mu=mf(2,2,r['right_middle_change'])
    sf,_,_,refs=bind()
    u,x,y,z=s.symbols('u x y z',real=True)
    def bloch(F):
        H=F.to_Matrix()
        return ((H[0,0]+H[1,1])*u+(H[0,1]+H[1,0])*x+
                s.I*(H[0,1]-H[1,0])*y+(H[0,0]-H[1,1])*z)/2
    cases=[]
    for name,group,st,w,c in (('A',0,12,s.Rational(4),-s.Rational(6341,25)),
                              ('D',1,0,s.Rational(1,4),-s.Rational(6341,400))):
        ii=list(range(st,st+4))
        A=da(G.extract([st,st+1],ii))
        B=da(G.extract([st+2,st+3],ii))*da(mu)
        assert A.hstack(B).rank()==4
        oi=list(range(4*group,4*group+4))
        F0=sf[0]['Si'].extract(oi,oi)
        F1=sf[1]['Si'].extract(oi,oi)
        H=F0+F1.scalarmul(w)
        a0=da(A)*H*A
        b0=da(B)*H*B
        c0=da(A)*H*B
        J=dm(s.hessian(s.expand(bloch(a0)*bloch(b0)-bloch(c0)*s.conjugate(bloch(c0))),
                       [u,x,y,z])/2-c*s.diag(-1,1,1,1))
        ds=[pd(R) for R in (a0,b0,J)]
        cases.append(dict(vanishing_slot=name,right_weight=str(w),sphere_multiplier=str(c),
                          two_diagonal_blocks=[entries(a0),entries(b0)],cross_block=entries(c0),
                          positive_sphere_certificate=entries(J),leading_principal_minors=ds))
    rec=dict(schema='p05-rank-three-t0-shared-slot-sign-v1',atlas_sha256=h,vanishing_slot_sha256=oh,
             source=refs,cases=cases,eliminated='(1,1), tL=tR=0, either outer slot vanishes, J positive definite',
             remaining_in_same_stratum='shared J must have inertia (2+,1-); not shown feasible',
             scope='requires both t=0; does not exclude a t=0 side with t=1 or t=2 partner')
    data=(json.dumps(rec,indent=2)+'\n').encode(); a.out.write_bytes(data)
    print(sha256(data).hexdigest())


if __name__=='__main__':
    main()
