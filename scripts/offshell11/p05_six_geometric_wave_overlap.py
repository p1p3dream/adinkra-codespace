"""Can the proposed independent geometric spinor be determined by old odd wave classes?"""
import json
from p05_doublet_gauge_spin32 import Data,Fiber,point,rank,join,zero,eye,Z,s,linear
from p05_six_silent_one_form_exact import ns,piv

def main():
    D=Data();gb,gf,g2=D.gauge_coefficients()
    h=s.SparseMatrix.diag(eye(14),Z(44,44))
    out=[]
    for i,k in [(1,1),(2,5)]:
        p=[0]*11;p[0]=p[i]=k
        F=Fiber(D,p,gb,gf,g2)
        b=F.redB[:,piv(F.redB)]
        u=b*ns(F.kb*b)
        assert u.cols==32 and zero(h*F.redB-F.redB*h)
        # Same ordinary gradient gauges, independently applied to the new spinor.
        m=join([v*h*u for v in F.fb]); c=join([v*(eye(58)-h)*u for v in F.fb])
        old=m+c; geom=-m
        assert zero(F.kf*m) and zero(F.kf*c)
        ranks=list(map(rank,(m,c,old,old.col_join(geom))))
        assert ranks[3]==ranks[0]+ranks[1] # disjoint bosonic input channels
        assert ranks==[28,32,32,60]
        out.append(dict(p=p,metric_generated=ranks[0],form_generated=ranks[1],
                        old_generated=ranks[2],joint_with_geometric=ranks[3],
                        new_on_old_wave_relations=ranks[3]-ranks[2]))
    print(json.dumps(dict(schema='p05-geometric-spinor-wave-overlap-v1',cases=out,
        scope='fixed bosonic section and old plus independent spinor gradients; actual old bosonic waves'),indent=2))
if __name__=='__main__':main()
