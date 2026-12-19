"""An exact left-ideal circuit for joint H multiplication on the profile quartic."""
import argparse
from hashlib import sha256
import json

import numpy as np
import sympy as s

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import Dlt,Hn
from p05_doublet_carrier_rank4_axis_curve_branch import raw,adj,det,mm,cols,sub
from p05_doublet_carrier_rank4_both_two_nonpure_offdiag_witness import rr
from p05_doublet_carrier_rank4_left_projection import J,ROOT,frames

INPUTS=(
    ("p05_doublet_carrier_rank4_axis_t0_factored-20261202.json",
     "499c25c99ec04c2a1c037ed1dc1c0057849a8d13a9bd7411aafffd0ff6ce8485"),
    ("p05_doublet_carrier_rank4_axis_curve_branch-20261202.json",
     "724244e5a0090e15464a3bd10ebcff3fc8de8458c89af836ff7b7445f8d009a2"),
)


class Tape:
    def __init__(self):
        self.nodes=[]
        self.memo={}
        self.constants={}
        self.zero=self.const(0)
        self.one=self.const(1)

    def node(self,*key):
        k=self.memo.get(key)
        if k is None:
            k=len(self.nodes)
            self.nodes.append(key)
            self.memo[key]=k
        return Expr(self,k)

    def const(self,val):
        a,b=s.sympify(val).as_real_imag()
        t=self.node("const",str(a),str(b))
        self.constants[t.i]=(a,b)
        return t

    def lift(self,v):
        if isinstance(v,Expr):
            assert v.t is self
            return v
        return self.const(v)


class Expr:
    __slots__=("t","i")
    def __init__(self,t,i):
        self.t=t
        self.i=i

    def _do(self,k,u):
        if isinstance(u,Poly):
            return NotImplemented
        t=self.t
        u=t.lift(u)
        a,b=self.i,u.i
        if k=="add":
            if not a:return u
            if not b:return self
            if a==b:return t.const(2)*self
        if k=="mul":
            if not (a and b):return t.zero
            if a==1:return u
            if b==1:return self
        if a in t.constants and b in t.constants:
            q,r=t.constants[a];s0,w=t.constants[b]
            if k=="add":return t.const(q+s0+(r+w)*s.I)
            if k=="mul":return t.const(q*s0-r*w+(q*w+r*s0)*s.I)
        if k in ("add","mul") and b<a:
            a,b=b,a
        return t.node(k,a,b)

    def __add__(self,u):return self._do("add",u)
    __radd__=__add__
    def __mul__(self,u):return self._do("mul",u)
    __rmul__=__mul__

    def __neg__(self):
        if self.i in self.t.constants:
            a,b=self.t.constants[self.i]
            return self.t.const(-a-b*s.I)
        k=self.t.nodes[self.i]
        return Expr(self.t,k[1]) if k[0]=="neg" else self.t.node("neg",self.i)

    def __sub__(self,u):return self+-u
    def __rsub__(self,u):return -self+u

    def inv(self):
        assert self.i
        if self.i in self.t.constants:
            a,b=self.t.constants[self.i]
            return self.t.const((a-b*s.I)/(a*a+b*b))
        return self.t.node("inv",self.i)


class Poly:
    """Small polynomials in ell, optionally modulo a prescribed monic quartic."""
    __slots__=("t","c","f")
    def __init__(self,t,c,f=None):
        self.t=t;self.f=f
        self.c=[t.lift(u) for u in c]
        if f is not None:
            n=len(f)
            for k in range(len(c)-1,n-1,-1):
                q=self.c.pop()
                if q.i:
                    for j,w in enumerate(f):
                        self.c[k-n+j]=self.c[k-n+j]-q*w
        while self.c and not self.c[-1].i:
            self.c.pop()

    def coeff(self,k):
        return self.c[k] if k<len(self.c) else self.t.zero

    def fix(self,u):
        if isinstance(u,Poly):
            assert u.t is self.t and u.f is self.f
            return u
        return Poly(self.t,[u],self.f)

    def __add__(self,u):
        u=self.fix(u)
        return Poly(self.t,[self.coeff(k)+u.coeff(k) for k in range(max(len(self.c),len(u.c)))],self.f)
    __radd__=__add__

    def __mul__(self,u):
        u=self.fix(u)
        out=[self.t.zero for _ in range(len(self.c)+len(u.c)-1)]
        for i,a in enumerate(self.c):
            for j,b in enumerate(u.c):
                out[i+j]=out[i+j]+a*b
        return Poly(self.t,out,self.f)
    __rmul__=__mul__

    def __neg__(self):return Poly(self.t,[-a for a in self.c],self.f)
    def __sub__(self,u):return self+-u
    def __rsub__(self,u):return -self+u

    def evaluate(self,a):
        ans=self.t.zero
        for v in self.c[::-1]:
            ans=ans*a+v
        return ans

    def mulmat(self):
        assert self.f is not None
        return [list(v) for v in zip(*[
            [(self*Poly(self.t,[0]*j+[1],self.f)).coeff(i)for i in range(len(self.f))]
            for j in range(len(self.f))])]


def build(profile_only=False):
    T=Tape()
    x=[T.node("var",k)for k in range(3)]
    L=Poly(T,[0,1])
    X=x[0]+2*x[1]+3*x[2]
    fourth=T.const(s.Rational(1,4))
    def mat(M):
        return [[T.const(v)for v in row]for row in M.tolist()]
    J0=mat(J)
    pf=[[mat(M)for M in side]for side in frames]
    c=[[mat(M)for M in side]for side in Dlt]
    tn0=Hn[0][0][6:12,:].row_join(Hn[0][1][6:12,:])
    N=mat(s.Matrix.hstack(*tn0.nullspace()))

    def prof(v,k):
        n=[[[1],*[ [q] for q in x ]],[[1],[(L-X-5*v)*fourth],[v],[4]]]
        mat0=cols(*(mm(sub(J0,range(4*k,4*k+4),range(4*j,4*j+4)),mm(pf[i][j],n[i]))
                    for i in range(2)for j in range(2)))
        return det(mat0)

    half=T.const(s.Rational(1,2))
    coeffs=[]
    for k in range(2):
        minus,zero,plus=[prof(v,k)for v in (-1,0,1)]
        # Each profile is quadratic in the two affine right coordinates.
        # After substitution, coefficients of v^2, v, 1 have ell degrees 0,1,2.
        coeffs.append(tuple(Poly(T,q.c[:limit]) for q,limit in
                      zip(((plus+minus)*half-zero,(plus-minus)*half,zero),(1,2,3))))
    (a,b,c0),(d,e,f0)=coeffs
    lam=a*e-d*b
    mu=a*f0-d*c0
    E=mu*mu-lam*(b*f0-e*c0)
    lc=E.coeff(4)
    assert len(E.c)==5
    if profile_only:
        return T,x,E,lam,mu,(J0,pf,c,N,None)
    lc_inv=lc.inv()
    monic=[E.coeff(i)*lc_inv for i in range(4)]
    lam0=Poly(T,lam.c,monic)
    mul=lam0.mulmat()
    nl=det(mul)
    linv=[r[0]*nl.inv() for r in adj(mul)]
    v=-Poly(T,mu.c,monic)*Poly(T,linv,monic)
    y1=(Poly(T,[0,1],monic)-X-5*v)*fourth
    eq,regular=raw((J0,pf,c,N,None),x+[y1,v],0,regularity_data=True)
    _,_,D,Q,R=eq
    Dm=D.mulmat()
    Qm=Q.mulmat()
    A=cols(Dm,Qm)
    U=sub(A,(1,2,3),(0,1,2))
    b0=sub(A,(0,),(0,1,2))
    delta=det(U)
    w=mm(b0,adj(U))[0]
    residual=[delta*A[0][j]-sum(w[i]*A[i+1][j]for i in range(3))for j in range(3,8)]
    ell=-w[0]*delta.inv()
    def ids(x):
        if isinstance(x,Expr):return x.i
        return [ids(u)for u in x]
    outputs=dict(
        R=R,quartic_leading_coefficient=lc,monic_quartic_coefficients_0_to_3=monic,
        lambda_norm=nl,DH_in_quartic=[D.coeff(i)for i in range(4)],
        QH_in_quartic=[Q.coeff(i)for i in range(4)],joint_map=A,pivot=delta,
        rank3_left_residuals=residual,recovered_ell=ell,
        recovered_y1=y1.evaluate(ell),recovered_y2=v.evaluate(ell),
        sheet_regularity_tests=[x[2]]+[q.evaluate(ell) if isinstance(q,Poly) else q for q in regular],
    )
    return T, {k:ids(v)for k,v in outputs.items()}


def iroot(p,k):
    m=p**k
    q,n=5,p
    while n<m:
        q+=n*(-((q*q+1)//n)*pow(2*q,-1,p)%p)
        n*=p
    assert q*q%m==m-1
    return q


def evaluate(T,x,mod,root,jet=False):
    tab=[]
    grad=[]
    for n in T.nodes:
        op=n[0]
        if op=="const":
            def rat(t):
                u,v=map(int,t.split("/"))if "/"in t else (int(t),1)
                return u*pow(v,-1,mod)%mod
            v=rat(n[1])+root*rat(n[2])
            g=[0,0,0]
        elif op=="var":
            v=x[n[1]]
            g=[int(k==n[1])for k in range(3)]
        elif op=="neg":
            v=-tab[n[1]]
            g=[-u for u in grad[n[1]]]
        elif op=="inv":
            v=pow(tab[n[1]],-1,mod)
            g=[-v*v*u for u in grad[n[1]]]
        elif op=="add":
            a,b=n[1:]
            v=tab[a]+tab[b]
            g=[u+w for u,w in zip(grad[a],grad[b])]
        else:
            assert op=="mul"
            a,b=n[1:]
            v=tab[a]*tab[b]
            g=[tab[a]*w+tab[b]*u for u,w in zip(grad[a],grad[b])]
        tab.append(v%mod)
        grad.append([q%mod for q in g])
    return grad if jet else tab


def pick(out,values):
    if isinstance(out,int):return values[out]
    return [pick(u,values)for u in out]


def audit(T,outputs,branch):
    x=[12,9,2]
    v=evaluate(T,x,13,5)
    rec={k:pick(q,v)for k,q in outputs.items()}
    assert rec["rank3_left_residuals"]==[0]*5 and rec["R"]==0
    assert (rec["recovered_ell"],rec["recovered_y1"],rec["recovered_y2"])==(0,6,1)
    assert rec["monic_quartic_coefficients_0_to_3"]==[0,6,8,11]
    assert rec["pivot"]==1 and rec["lambda_norm"] and all(rec["sheet_regularity_tests"])
    A=np.array(rec["joint_map"],dtype=np.int64)
    assert len(rr(A)[1][1])==3
    jac=evaluate(T,x,13,5,jet=True)
    left=[jac[q] for q in [outputs["R"],*outputs["rank3_left_residuals"]]]
    minor=rr(np.array(left,dtype=np.int64))[1]
    assert len(minor[1])==3
    pk=branch["p_precision"]
    large=evaluate(T,branch["base_lift_mod_p_power"][:3],13**pk,iroot(13,pk))
    lifted={k:pick(outputs[k],large)for k in ("R","rank3_left_residuals","recovered_y1","recovered_y2")}
    assert lifted["R"]==0 and lifted["rank3_left_residuals"]==[0]*5
    assert [lifted["recovered_y1"],lifted["recovered_y2"]]==branch["base_lift_mod_p_power"][3:]
    return dict(split_prime=13,marked_left=x,circuit_gates=len(T.nodes),scalar_inverses=sum(q[0]=="inv"for q in T.nodes),
                marked_specialization=rec,left_differential_order=["R","D_ell3","Q_1","Q_ell","Q_ell2","Q_ell3"],
                left_differential_mod_13=left,left_differential_unit_minor=minor,p_adic_precision=pk,
                sheet_regularity_order=["x3","hL4","hR4","detT","w1","w2","w3","w4"],
                lifts_at_same_marked_left=lifted)


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--emit-circuit",action="store_true")
    a=p.parse_args()
    previous=[]
    for name,sha in INPUTS:
        data=(ROOT/"docs/11d-offshell-work/P05"/name).read_bytes()
        assert sha256(data).hexdigest()==sha
        previous.append(json.loads(data))
    T,outputs=build()
    circ=dict(field="Q(i)",input_variables=["x1","x2","x3"],nodes=T.nodes,outputs=outputs)
    if a.emit_circuit:
        print(json.dumps(circ,separators=(",",":")))
        return
    out=audit(T,outputs,previous[1])
    print(json.dumps(dict(input_sha256=[x[1]for x in INPUTS],
                         circuit_sha256=sha256(json.dumps(circ,separators=(",",":")).encode()).hexdigest(),
                         **out,
                         scope="Exact left rank-three ideal circuit and unique-sheet recovery; no global finite length or enumerated roots."),
                     indent=2))


if __name__=="__main__":
    main()
