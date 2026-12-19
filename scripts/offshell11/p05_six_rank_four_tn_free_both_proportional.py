"""Two deficient pure-slot reads: a finite necessary ratio divisor and the equal-ratio obstruction."""
import json
from itertools import combinations
import sympy as s
from p05_six_rank_four_tn_free_one_pure_curve import J,frames,read
from p05_six_rank_four_tn_free_one_pure_outer_divisor import compute,R,u,v,Hn,Dlt

r=s.Symbol('r')


def common_gcd(polys):
    nonzero=[p for p in polys if not p.is_zero]
    assert nonzero
    g=nonzero[0]
    for p in nonzero[1:]:
        g=g.gcd(p)
    return g.monic()


def profile_frame(i):
    # Match the first-slot reads; then impose left = r times right on the last slot.
    def readmap(k,j):return J[4*k:4*k+4,4*j:4*j+4]*frames[i][j]
    B=s.Matrix.hstack(*readmap(0,0).col_join(-readmap(1,0)).T.nullspace()).T
    A=B[:,:4]*readmap(0,1)
    D=B[:,4:]*readmap(1,1)
    cols=frames[i][1].rref()[1]
    assert len(cols)==3 and B.rows==5
    A,D=A[:,list(cols)],D[:,list(cols)]
    P=A-r*D
    assert common_gcd([s.Poly(P[list(ix),:].det(method='domain-ge'),r,domain=s.QQ_I)
                       for ix in combinations(range(5),3)]).is_one

    def syzygies(d):
        m=s.zeros(3*(d+2),5*(d+1))
        for j in range(d+1):
            m[3*j:3*j+3,5*j:5*j+5]=A.T
            m[3*j+3:3*j+6,5*j:5*j+5]=-D.T
        return [s.Matrix([[sum(r**j*row[5*j+k] for j in range(d+1)) for k in range(5)]])
                for row in m.nullspace()]

    linear=syzygies(1)
    assert len(linear)==1
    L=linear[0]
    U=next(L.col_join(z) for z in syzygies(2) if L.col_join(z).subs(r,2).rank()==2)
    assert (U*P).applyfunc(s.expand).is_zero_matrix
    assert common_gcd([s.Poly(U[:,list(ix)].det(),r,domain=s.QQ_I)
                       for ix in combinations(range(5),2)]).is_one
    H=s.Matrix([[u,v]])*U*B
    return [H[:,:4],H[:,4:]]


def forms(i,H):
    f,d,_,_=compute(i,responses=H)
    _,e,_,_=compute(i,responses=H,normal_column=2,middle=1)
    polys=[s.Poly(R.to_sympy(z),u,v,domain=s.QQ_I) for z in (f,d,e)]
    assert [p.total_degree() for p in polys]==[4,17,17] and all(p.is_homogeneous for p in polys)
    return polys


def direct(i,H):
    j=1-i
    E=s.diag(*H)*J
    def tab(k):return s.Matrix.vstack(*[E[:,4*l:4*l+4]*frames[k][l] for l in (0,1)])
    A,M=tab(i),tab(j)
    assert A[:,:2].rank()==M[:,:2].rank()==A.rank()==2 and M.rank()==3
    n=M.nullspace()[0]
    z=s.Matrix([[-n[3],n[2]]])
    l=next(x for x in (0,1) if z[x])
    def ann(g):return s.Matrix.hstack(*g.T.nullspace()).T
    ap,aq=ann(A[:,:2]),ann(M[:,:2])
    hp=s.Matrix.hstack(*H[i].nullspace())
    def draw(tn,t,b):
        op=s.Matrix.vstack(*[tn*Hn[i][a][6:12,:] for a in (0,1)])
        delta=t*s.eye(2)[:,j:j+1]*z
        oq=s.Matrix.vstack(*[tn*Hn[j][a][6:12,:]+delta*Dlt[j][a] for a in (0,1)])
        return s.Matrix(list(ap*op*hp)+list(aq*(oq-b*M[:,2+l]*H[j])))
    zero=s.zeros(2,6)
    C=s.Matrix.hstack(*[draw(s.eye(12)[:,k].reshape(2,6),0,0) for k in range(12)],
                      draw(zero,1,0),draw(zero,0,1))
    ker=C.nullspace()
    assert C.shape==(14,14) and len(ker)==4 and all(row[12]==0 for row in ker)
    return C.cols-len(ker)


def case(i):
    H=profile_frame(i)
    at=lambda x:[h.subs(r,x) for h in H]
    f,d,e=forms(i,at(2))
    c=next(k for k in range(5) if common_gcd([f,d+k*e]).is_one)
    assert common_gcd(forms(i,at(-1))).is_one
    g=common_gcd(forms(i,at(1)))
    p=s.Poly(g.as_expr().subs(v,1),u,domain=s.QQ_I)
    assert g.total_degree()==p.degree()==2
    fac=p.factor_list()[1]
    assert len(fac)==2 and all(z.degree()==a==1 for z,a in fac)
    pts=[]
    for f,a in fac:
        t=-f.nth(0)/f.nth(1)
        rank=direct(i,[h.subs({u:t,v:1}) for h in at(1)])
        pts.append(dict(fibre_coordinate=str(t),common_lift_rank=rank,partner_deviation_scale_zero=True))
    return dict(pure_side=i,frame=[[str(s.expand(x)) for x in h] for h in H],
                specialization_with_nonzero_resultant=2,linear_combination=c,
                ratio_degree_bound=204,minus_one_homogeneous_gcd='1',plus_one_points=pts)


if __name__=='__main__':
    _,sh=read('six-rank-four-tn-free-zero-read-no-20261202.json',
              'e611253278e5702936846af000d24bb994f68e07b17f5656153fb08be8dd8bcf')
    print(json.dumps(dict(source=sh,cases=[case(i) for i in (0,1)],
                          scope='one pure; both slots have two proportional nonzero reads; necessary ratio bound only'),
                     indent=2))
