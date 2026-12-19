"""Certified local Hensel branch and exact modular reconstruction screens."""
import argparse
from hashlib import sha256
from itertools import permutations
import json

import sympy as s
from flint import nmod_mat, nmod_poly

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import Dlt, Hn
from p05_doublet_carrier_rank4_left_projection import J, ROOT, frames
from p05_doublet_carrier_rank4_projection_axis_sharpness import X_LEFT, Y_H

AXIS = ("p05_doublet_carrier_rank4_axis_curve_support-20261202.json",
        "141847bc81b11d265e82862bdcf720937de55e068e8a02c0438b44834d867816")
P = 13
VARIABLES = ("x1", "x2", "x3", "y1", "y2")


def det(M):
    n=len(M)
    return sum(((-1)**sum(a[i]>a[j] for i in range(n) for j in range(i+1,n))
                *prod(M[i][a[i]] for i in range(n))
                for a in permutations(range(n))),0)


def prod(values):
    ans=1
    for v in values:
        ans=ans*v
    return ans


def sub(M,rows,cols):
    return [[M[i][j] for j in cols]for i in rows]


def adj(M):
    n=len(M)
    return [[(-1)**(i+j)*det(sub(M,[r for r in range(n) if r!=j],
                                [k for k in range(n) if k!=i]))for j in range(n)]for i in range(n)]


def mm(A,B):
    return [[sum(a*b for a,b in zip(row,col))for col in zip(*B)]for row in A]


def cols(*As):
    return [sum((list(x) for x in row),[])for row in zip(*As)]


class Dual:
    """First derivatives in the five non-parameter coordinates."""
    __slots__=("a","d")
    def __init__(self,a,d=None):
        self.a=a
        self.d=d

    def __add__(self,u):
        if not isinstance(u,Dual):
            return Dual(self.a+u,self.d)
        d=(u.d if self.d is None else self.d if u.d is None else
           [a+b for a,b in zip(self.d,u.d)])
        return Dual(self.a+u.a,d)

    __radd__=__add__

    def __neg__(self):
        return Dual(-self.a,None if self.d is None else [-d for d in self.d])

    def __sub__(self,u):
        return self+-u

    def __rsub__(self,u):
        return -self+u

    def __mul__(self,u):
        if not isinstance(u,Dual):
            return Dual(self.a*u,None if self.d is None else [a*u for a in self.d])
        if self.d is None and u.d is None:
            d=None
        elif self.d is None:
            d=[self.a*b for b in u.d]
        elif u.d is None:
            d=[a*u.a for a in self.d]
        else:
            d=[self.a*b+a*u.a for a,b in zip(self.d,u.d)]
        return Dual(self.a*u.a,d)

    __rmul__=__mul__


def const(k):
    m=P**k
    root,step=5,P
    while step<m:
        root+=step*(-((root*root+1)//step)*pow(2*root,-1,P)%P)
        step*=P
    assert root*root%m==m-1

    def scalar(z):
        r,i=z.as_real_imag()
        a,b=map(int,r.as_numer_denom())
        c,d=map(int,i.as_numer_denom())
        return (a*pow(b,-1,m)+root*c*pow(d,-1,m))%m

    def matrix(M):
        return [[scalar(t)for t in row]for row in M.tolist()]

    N=s.Matrix.hstack(*Hn[0][0][6:12,:].row_join(Hn[0][1][6:12,:]).nullspace())
    return (matrix(J),[[matrix(a)for a in f]for f in frames],
            [[matrix(a)for a in f]for f in Dlt],matrix(N),root)


def raw(F,z,t,axis_data=False,regularity_data=False,right_normal=None,left_normal=None):
    """The same five polynomials as the characteristic-zero envelope."""
    J0,PF,C,N,_=F
    yr=[1,z[3],z[4],4+t] if right_normal is None else right_normal
    xl=[1,z[0],z[1],z[2]] if left_normal is None else left_normal
    n=[[[v] for v in xl],[[v] for v in yr]]
    r4=range(4)
    Pxy=[[mm(PF[i][k],n[i])for k in range(2)]for i in range(2)]
    JP=[[sub(J0,range(4*q,4*q+4),range(4*j,4*j+4))for j in range(2)]for q in range(2)]
    M=[cols(*(mm(JP[q][k],Pxy[i][k])for i in range(2)for k in range(2)))
       for q in range(2)]
    h=[[(-1)**(3+i)*det(sub(A,[r for r in r4 if r!=i],range(3)))for i in r4]
       for A in M]
    E=mm([h[0]+[0]*4,[0]*4+h[1]],J0)
    G,A,Ci=[],[],[]
    for i,order in enumerate(((0,1),(1,0))):
        prof=sum((mm(sub(E,range(2),range(4*j,4*j+4)),PF[i][j])for j in order),[])
        G.append(sub(prof,r4,range(2)))
        A.append(mm(sub(prof,r4,[2]),[h[i]]))
        zz=[[0,0],[0,0]]
        zz[i]=[-n[i][3][0],n[i][2][0]]
        Ci.append(sum((mm(zz,C[i][j])for j in order),[]))
    T=cols(*G)
    ta=adj(T)[:2]
    td=det(T)
    TN=[]
    for k,B in enumerate((A[0],Ci[0],A[1],Ci[1])):
        side=-1 if k%2 else 1
        O=mm(G[0],mm(ta,B))
        O=[[(td*b-o)*side if k<2 else o*side for b,o in zip(br,orr)]
           for br,orr in zip(B,O)]
        TN.append([u for row in mm(cols(O[:2],O[2:]),N)for u in row])
    S=list(zip(*TN))
    w=[(-1)**(3+j)*det(sub(S,range(3),[k for k in r4 if k!=j]))for j in r4]
    # Coefficients of the binary-quadratic pure right-axis profiles.
    bs=[]
    for q in range(2):
        two=[mm(JP[q][k],Pxy[0][k])for k in range(2)]
        def ev(a,b):
            u=[[a],[b],[0],[0]]
            return det(cols(*two,*(mm(JP[q][k],mm(PF[1][k],u))for k in range(2))))
        c,a=ev(1,0),ev(0,1)
        bs.append((a,ev(1,1)-a-c,c))
    (a,b,c),(d,e,f)=bs
    l0,l1=a*f-d*c,a*e-d*b
    if axis_data:
        return l0,l1
    axis=l0*l0-l1*(b*f-e*c)
    equations=[det(B)for B in M]+[det(S),-xl[3]*w[0]*w[1]+yr[3]*w[2]*w[3],axis]
    if regularity_data:
        return equations,[h[0][3],h[1][3],td,*w]
    return equations


def inverse(A,m,N):
    d=len(A)
    zero=nmod_poly([],m)
    B=[list(row)+[nmod_poly([int(i==j)],m)for j in range(d)]for i,row in enumerate(A)]
    for i in range(d):
        pivot=next(j for j in range(i,d) if int(B[j][i][0])%P)
        B[i],B[pivot]=B[pivot],B[i]
        p=B[i][i].inverse_series_trunc(N)
        B[i]=[(v*p).truncate(N)for v in B[i]]
        for j in range(d):
            if j!=i and B[j][i]!=zero:
                c=B[j][i]
                B[j]=[(a-c*b).truncate(N)for a,b in zip(B[j],B[i])]
    return [row[d:]for row in B]


def eval_system(F,z,t,want_jac=False):
    if want_jac:
        m=t.modulus()
        eye=[[nmod_poly([int(i==j)],m)for j in range(5)]for i in range(5)]
        out=raw(F,[Dual(v,b)for v,b in zip(z,eye)],t)
        return [v.a for v in out],[v.d for v in out]
    return raw(F,z,t)


def p_step(k,z):
    m=P**k
    F=const(k)
    tp=nmod_poly([],m)
    x=[nmod_poly([v],m)for v in z]
    f,j=eval_system(F,x,tp,True)
    v=mm(inverse(j,m,1),[[a]for a in f])
    xx=[(a-b[0]).truncate(1)for a,b in zip(x,v)]
    assert all(not f for f in eval_system(F,xx,tp))
    return [int(a[0])for a in xx]


def t_lift(N,k,rec):
    F=const(k)
    m=P**k
    points=[*X_LEFT[1:],*Y_H[1:3]]
    a=1
    while a<k:
        a=min(2*a,k)
        points=p_step(a,points)
    z=[nmod_poly([v],m)for v in points]
    t=nmod_poly([0,1],m)
    a=1
    zero=nmod_poly([],m)
    _,jac0=eval_system(F,z,zero,True)
    old=rec["raw_H_differential"]
    jac_mod=[[int(q[0])%P for q in row]for row in jac0]
    assert jac_mod[:4]==[r[:5]for r in old]
    rr0=[*rec["common_R_differential"],0,0]
    q=next(i for i,v in enumerate(rr0) if v)
    ratio=jac_mod[4][q]*pow(rr0[q],-1,P)%P
    assert ratio and jac_mod[4]==[ratio*v%P for v in rr0]
    jacdet=int(nmod_mat(jac_mod,P).det())%P
    assert jacdet
    while a<N:
        a=min(2*a,N)
        f,J=eval_system(F,z,t,True)
        v=mm(inverse(J,m,a),[[g.truncate(a)]for g in f])
        z=[(p-q[0]).truncate(a)for p,q in zip(z,v)]
    assert all(not g.truncate(N) for g in eval_system(F,z,t))
    return F,z,points,jacdet


def screens(z,grid,N,fast=False):
    p=[nmod_poly([int(v)%P for v in g],P)for g in z]
    ell=sum((q*(j+1)for j,q in enumerate(p)),nmod_poly([],P))
    F13=const(1)
    a,b=raw(F13,p,nmod_poly([0,1],P),axis_data=True)
    u=(-a*b.inverse_series_trunc(N)).truncate(N)
    assert int(b[0])
    def rectangle(q,d_t,d_q):
        powers=[nmod_poly([1],P)]
        for k in range(d_q):
            powers.append((powers[-1]*q).truncate(N))
        vectors=[]
        for p0 in powers:
            col=[int(a)for a in p0]+[0]*(N-len(p0))
            for j in range(d_t+1):
                vectors.append([0]*j+col[:N-j])
        return dict(row_count=N,column_count=len(vectors),rank=nmod_mat(vectors,P).rank(),
                    t_degree=d_t,coordinate_degree=d_q)

    named=[*zip(VARIABLES,p),("ell",ell),("pure_axis_u",u)]
    blocks=[]
    for name,q in named:
        blocks.append(dict(coordinate=name,**rectangle(q,grid,grid)))
        if fast and name in ("ell","pure_axis_u"):
            for a,b in ((127,7),(7,127)):
                blocks.append(dict(coordinate=name,**rectangle(q,a,b)))
    coords=dict(coordinate_leading_jets_mod_13={name:[int(q[0]),int(q[1])]for name,q in named},
                pure_axis_linear_eliminant_unit_mod_13=int(raw(F13,p,nmod_poly([0,1],P),
                                                               axis_data=True)[1][0]))
    return blocks,coords

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--t-precision",type=int,default=2048)
    parser.add_argument("--p-precision",type=int,default=12)
    parser.add_argument("--grid",type=int,default=31)
    parser.add_argument("--asymmetric",action="store_true")
    args=parser.parse_args()
    assert 1 <= args.p_precision <= 12 and args.t_precision >= (args.grid+1)**2
    name,dig=AXIS
    b=(ROOT/"docs/11d-offshell-work/P05"/name).read_bytes()
    assert sha256(b).hexdigest()==dig
    arc=json.loads(b)
    _,z,points,jacdet=t_lift(args.t_precision,args.p_precision,arc)
    blocks,coords=screens(z,args.grid,args.t_precision,args.asymmetric)
    xdeg=arc["left_projection_degree_upper_bound"]
    ydeg=arc["right_projection_degree_upper_bound"]
    for b in blocks:
        w={**{k:xdeg for k in VARIABLES[:3]},**{k:ydeg for k in VARIABLES[3:]},
           "ell":xdeg+ydeg,"pure_axis_u":4*xdeg}[b["coordinate"]]
        b["upper_zero_order_for_a_nonzero_curve_restriction"]=b["t_degree"]*ydeg+b["coordinate_degree"]*w
    print(json.dumps(dict(
        source_sha256=dig,t_parameter="y3-4",residue_point=[*X_LEFT[1:],*Y_H[1:3]],
        variables=VARIABLES,p_precision=args.p_precision,t_precision=args.t_precision,
        base_lift_mod_p_power=points,
        first_coefficients_by_variable=[[int(p[k])for k in range(16)]for p in z],
        complete_series_sha256=sha256(json.dumps([[int(p[k])for k in range(args.t_precision)]for p in z],
                                                  separators=(",",":")).encode()).hexdigest(),
        all_five_raw_equations_zero_to_precision=True,
        raw_five_square_determinant_mod_13=jacdet,
        grid_max_degree_in_both_coordinates=args.grid,
        candidate_linear_form_weights=[1,2,3,4,5],
        reconstruction_screens=blocks,
        **coords,
        exact_scope="Unique complete-local Hensel branch; reconstruction ranks only, no global factor or generic-sheet separation asserted.",
    ),indent=2))


if __name__=="__main__":
    main()
