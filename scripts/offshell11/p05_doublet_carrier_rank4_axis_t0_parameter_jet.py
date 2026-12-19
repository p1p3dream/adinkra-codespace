"""Treat x2=9+s as a genuine first-order parameter, retaining all eight z slots."""
import argparse
from collections import Counter
import json
from time import monotonic

from flint import nmod_poly
import sympy as s

from p05_doublet_carrier_rank4_axis_t0_affine_line import (
    AXIS, P, TT, ONE, Z0, source, bound, residue_constant, load,
)
from p05_doublet_carrier_rank4_axis_t0_three_equations import prune,deps

ZZ=(Z0,Z0)
OO=(ONE,Z0)


def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[0],-a[1]
def sub(a,b):return add(a,neg(b))
def mul(a,b):return a[0]*b[0],a[0]*b[1]+a[1]*b[0]
def nonzero(a):return bool(a[0]or a[1])


def ratio(a,b):
    """Exact division in F13[t][s]/s^2 with nonzero constant denominator."""
    q,r=divmod(a[0],b[0])
    assert not r
    w,f=divmod(a[1]-q*b[1],b[0])
    assert not f
    return q,w


def modulus():
    x1,x2,x3=s.symbols("x1 x2 x3")
    R=s.Poly(s.sympify(load(AXIS)["monic_resultant_mod_13"].replace("^","**")),
             x1,x2,x3,modulus=P)
    t,z=s.symbols("t z")
    vals={x1:12+t,x2:9,x3:z}
    p0=s.Poly(R.as_expr().subs(vals),z,t,modulus=P)
    p1=s.Poly(R.diff(x2).as_expr().subs(vals),z,t,modulus=P)
    def row(f):
        return [nmod_poly([int(a) for a in s.Poly(f.as_expr().coeff(z,i),
                       t,modulus=P).all_coeffs()[::-1]],P) for i in range(9)]
    r,d=row(p0),row(p1)
    assert r[8].degree()==0 and r[8] and not d[8]
    scale=pow(int(r[8][0]),-1,P)
    return tuple((a*scale,b*scale)for a,b in zip(r[:8],d[:8]))


class A:
    def __init__(self,R):self.R=R
    def trim(self,a):
        while a and not nonzero(a[-1]):a.pop()
        return tuple(a)
    def add(self,a,b):
        n=min(len(a),len(b))
        return self.trim([add(a[i],b[i])for i in range(n)]+list(a[n:])+list(b[n:]))
    def neg(self,a):return tuple(neg(x)for x in a)
    def mul(self,a,b):
        if not a or not b:return ()
        if len(a)==1:return self.trim([mul(a[0],q)for q in b])
        if len(b)==1:return self.trim([mul(q,b[0])for q in a])
        c=[ZZ]*(len(a)+len(b)-1)
        for i,u in enumerate(a):
            if nonzero(u):
                for j,v in enumerate(b):
                    if nonzero(v):c[i+j]=add(c[i+j],mul(u,v))
        for k in range(len(c)-1,7,-1):
            q=c.pop()
            if nonzero(q):
                for j in range(8):
                    if nonzero(self.R[j]):c[k-8+j]=sub(c[k-8+j],mul(q,self.R[j]))
        return self.trim(c)


def detnorm(a,f):
    cols=[a.mul(f,(ZZ,)*k+(OO,))for k in range(8)]
    M=[[c[j]if j<len(c)else ZZ for c in cols]for j in range(8)]
    sign=1
    prev=OO
    for k in range(7):
        q=next(i for i in range(k,8)if M[i][k][0])
        if q!=k:
            sign=-sign
            M[q],M[k]=M[k],M[q]
        p=M[k][k]
        for i in range(k+1,8):
            for j in range(k+1,8):
                M[i][j]=ratio(sub(mul(p,M[i][j]),mul(M[i][k],M[k][j])),prev)
        prev=p
    return M[-1][-1] if sign==1 else neg(M[-1][-1])


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--out")
    parser.add_argument("--seconds",type=int,default=35)
    args=parser.parse_args()
    nodes,out,_=prune(source(),("R","g4","g5"))
    counter=Counter(i for n in nodes for i in deps(n))
    for i in out.values():counter[i]+=1
    alg=A(modulus())
    V=(((TT+12,Z0),),((nmod_poly([9],P),ONE),),(ZZ,OO))
    cache={}
    start=monotonic()
    peak=[-1,-1]
    done={}
    for i,n in enumerate(nodes):
        op,*args0=n
        if op=="const":
            v=((nmod_poly([residue_constant(n)],P),Z0),)
        elif op=="var":v=V[args0[0]]
        elif op=="neg":v=alg.neg(cache[args0[0]])
        elif op=="add":v=alg.add(cache[args0[0]],cache[args0[1]])
        else:
            assert op=="mul"
            v=alg.mul(cache[args0[0]],cache[args0[1]])
        cache[i]=v
        for l in range(2):
            peak[l]=max(peak[l],max((q[l].degree()for q in v),default=-1))
        for k in deps(n):
            counter[k]-=1
            if not counter[k]:del cache[k]
        if monotonic()-start>args.seconds:break
    assert out["R"] not in cache or not cache[out["R"]]
    old=load(("p05_doublet_carrier_rank4_axis_t0_affine_line-20261202.json",
              "a25068f033d98f97c7b9f3c103ff5885ab5676426fbfb3bb9af7ee55820ec77a"))
    for k,a in out.items():
        if a not in cache or k=="R":continue
        jet=cache[a]
        base=[nmod_poly(c,P)for c in old["exact_coefficients_results"]["completed_equations"][k]]
        assert [v[0]for v in jet]==base
        n0,n1=detnorm(alg,jet)
        done[k]=dict(coefficient_t_degrees=[[w.degree()for w in v]for v in jet],
                     norm_base_degree=n0.degree(),norm_first_b_derivative_degree=n1.degree(),
                     norm_base_leading_coefficient=int(n0.leading_coefficient()) if n0 else 0,
                     norm_first_b_derivative_leading_coefficient=int(n1.leading_coefficient()) if n1 else 0,
                     exhibits_special_leading_drop=bool(n1.degree()>n0.degree()))
    ret=dict(parameter="b=9+s, s^2=0",x1="12+t",x3="z",split_prime=P,
             outputs=done,completed_nodes=i+1,total_nodes=len(nodes),peak_t_degrees=peak,
             elapsed_seconds=round(monotonic()-start,3),
             scope="First-order coefficient and norm arithmetic; no exact generic leading degree inferred from a truncation.")
    if args.out:
        with open(args.out,"w")as f:json.dump(ret,f,indent=2);f.write("\n")
    print(json.dumps(ret,indent=2))


if __name__=="__main__":
    main()
