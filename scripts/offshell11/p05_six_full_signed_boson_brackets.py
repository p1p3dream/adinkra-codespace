"""All 36 fixed-arrow brackets before equations, at two timelike covectors."""
import json
from p05_doublet_gauge_spin32 import Data, Fiber, eye, Z, point, linear, rank, zero

def main():
    D=Data(); gb,gf,_=D.gauge_coefficients()
    out=[]
    for name,p in [('time',point(1,0,0)),('tilted_time',point(2,1,1))]:
        gB,gF=linear(gb,p),linear(gf,p)
        rB,_=Fiber.time_section(D.B,gB,D.b0);rF,_=Fiber.time_section(D.F,gF,D.f0)
        assert rank(rB)==44 and rank(rF)==80
        f=[rF*linear(v,p) for v in D.fb]; b=[rB*q for q in D.bf]
        assert all(zero(q*gB) for q in f) and all(zero(q*gF) for q in b)
        gram=D.E.T*D.C*sum((p[i]*D.g[i] for i in range(11)),Z(32,32))*D.E
        checks=0; defects=[]
        for j in range(8):
            for k in range(j,8):
                residual=b[j]*f[k]+b[k]*f[j]-2*gram[j,k]*rB
                assert zero(residual), (name,j,k,rank(residual))
                checks+=1
            assert gram[j,j]!=0
            defects.append(rank(gram[j,j]*rF-f[j]*b[j]))
        assert defects==[36]*8
        out.append(dict(fibre=name,point=list(map(int,p)),boson_brackets_passing=checks,
                        fermion_diagonal_defect_ranks=defects))
    print(json.dumps(dict(schema='p05-signed-preeuler-brackets-v1',cases=out),indent=2))
if __name__=='__main__':main()
