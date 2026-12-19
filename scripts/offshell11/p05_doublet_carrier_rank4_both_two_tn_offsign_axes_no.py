"""Exact exclusion of both zero-response axes on the off-sign TN-present chart."""
from hashlib import sha256
from itertools import combinations
import json
import subprocess
import sys

import numpy as np
import sympy as s
from sympy.polys.polyclasses import ANP

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import Bmat,MB,A,B,mu,Hn,Dlt
from p05_doublet_carrier_spin4_returns import read

sys.set_int_max_str_digits(0)
Q=s.QQ_I
x,y,z,w,v=s.symbols('x y z w v')
HS=(x,y,z,w)
OUTER=[0,1,2,3,12,13,14,15]


def run(fs,variables,lex):
    def enc(f):
        p=s.Poly(f,*variables,domain=Q).clear_denoms()[1].as_expr()
        return str(p).replace('**','^').replace('I','ii')
    src=('ring R=(0,ii),('+','.join(map(str,variables))+'),dp;\nminpoly=ii^2+1;\n'
         +'ideal J='+','.join(map(enc,fs))+';\noption(redSB); ideal A=std(J); dim(A); vdim(A);\n')
    if lex:
        src+='ring S=(0,ii),(v,y,z,w),lp; minpoly=ii^2+1; ideal L=fglm(R,A); L;\n'
    else:
        src+='A;\n'
    out=subprocess.run(['Singular','-q'],input=src+'quit;\n',text=True,capture_output=True,check=True)
    assert '?' not in out.stdout and not out.stderr.strip(), 'Exact axis chart failed'
    return out.stdout.splitlines()


def pairtest(hraw,ff,axis,slot,J):
    m0=ff.rep.to_list()
    def el(q):return ANP(s.Poly(q,w,domain=Q).rem(ff).rep.to_list(),m0,Q)
    zero,one=el(0),el(1)
    Z=lambda r,c:np.full((r,c),zero,dtype=object)
    def co(M):return np.array([[el(e) for e in row] for row in M.tolist()],dtype=object)
    def rr(M,stop=None):
        X=M.copy();ps=[]
        for j in range(X.shape[1] if stop is None else stop):
            r=len(ps)
            k=next((i for i in range(r,X.shape[0]) if not X[i,j].is_zero),None)
            if k is None:continue
            X[[r,k],:]=X[[k,r],:]
            X[r,j:]/=X[r,j]
            for i in range(X.shape[0]):
                if i!=r and not X[i,j].is_zero:X[i,j:]-=X[r,j:]*X[i,j]
            ps.append(j)
            if len(ps)==X.shape[0]:break
        return X,ps
    def lk(M):
        X,ps=rr(M.T)
        f=[i for i in range(M.shape[0]) if i not in ps]
        N=Z(len(f),M.shape[0])
        for j,i in enumerate(f):
            N[j,i]=one
            for k,l in enumerate(ps):N[j,l]=-X[k,i]
        assert all(v.is_zero for v in (N@M).flat)
        return N

    hh=co(s.Matrix([hraw]))
    w0=(np.hstack([Z(1,4),hh]) if axis else np.hstack([hh,Z(1,4)]))@co(J)
    beta=[]
    for i in (0,1):
        own=np.vstack([w0[:,2*i:2*i+2],w0[:,4+2*i:6+2*i]])
        middle=np.vstack([w0@co(MB[i][k][OUTER,:]) for k in (0,1)])
        S,ps=rr(np.hstack([own,middle]),2)
        assert ps==[0,1]
        beta.append(S[:,2:])
    spaces=[]
    gL=co(s.eye(2).col_join(s.zeros(2)))
    gR=co(s.zeros(2).col_join(s.eye(2)))
    for j in (0,1):
        S=np.hstack([co(MB[0][j][12*j:12*j+4,:])-gL@beta[0],
                     co(MB[1][j][12*j:12*j+4,:])-gR@beta[1]])
        spaces.append(lk(S))
    U=spaces[slot]
    assert len(U)==2 and len(spaces[1-slot])==1
    # Responses of the enlarged slot, modulo the common pure outer line.
    quotient=lk(hh.T).T
    rows=OUTER[4*slot:4*slot+4]
    F=U@co(Bmat[0][rows,:])@quotient
    G=U@co(Bmat[1][rows,:])@quotient
    pairs=[]
    for j in (0,1):
        left=w0[:,4*j:4*j+2]
        right=w0[:,4*(1-j)+2:4*(1-j)+4]
        pairs.append(np.vstack([F*left[0,k]+G*right[0,k] for k in (0,1)]).T)
    _,piv=rr(np.vstack(pairs))
    assert len(piv)==4
    return dict(field_degree=ff.degree(),factor_sha256=sha256(str(ff.as_expr()).encode()).hexdigest(),
                allowed_slot_dimensions=[len(k) for k in spaces],paired_shift_rank=len(piv))


def main():
    drop,dh=read('p05_doublet_carrier_rank4_both_two_tn_graphdrop_atlas-20261202.json',
                 '177c53dcc3110abbe288b41e99e6c944827f3f50084d43c97e2202c70a8355b2')
    _,split=read('p05_doublet_carrier_rank4_both_two_tn_offsign_split_no-20261202.json',
                 'd657e8d975e2d1e276b13444c1d89169d7542d55baf5095aedbd9efdccff46d7')
    _,both=read('p05_doublet_carrier_rank4_both_two_tn_double_slot_glue-20261202.json',
                '6f8773e9d735cbfa6ebcb5314c9e6fe29c3e416920aaf3a3417fe8acb821eb6f')
    for c in drop['cases']:
        assert s.Poly(s.sympify(c['ratio_eliminant']),s.Symbol('b'),domain=Q).nth(0)!=0
        assert all([i,1] in c['boundary_unit_charts'] for i in range(4))
    assert mu==-s.eye(2)
    assert all(Hn[0][j]==Hn[1][1-j] and Dlt[0][j]==Dlt[1][1-j] for j in (0,1))
    h=s.Matrix([HS])
    J=Bmat[0][OUTER,:].row_join(Bmat[1][OUTER,:]).inv()
    N=s.Matrix.hstack(*A.row_join(B).nullspace())
    tn=s.expand((h*N[:4,:]).col_join(h*N[4:,:]).det())
    gL=s.eye(2).col_join(s.zeros(2));gR=s.zeros(2).col_join(s.eye(2))
    out=[]
    for axis in (0,1):
        E=((h.row_join(s.zeros(1,4)) if axis==0 else s.zeros(1,4).row_join(h))*J).applyfunc(s.expand)
        det=[];beta=[]
        for i in (0,1):
            g=E[:,2*i:2*i+2].col_join(E[:,4+2*i:6+2*i])
            det.append(s.expand(g.det()))
            m=(E*MB[i][0][OUTER,:]).col_join(E*MB[i][1][OUTER,:])
            beta.append((g.adjugate()*m).applyfunc(s.expand))
        for j in (0,1):
            S=(det[0]*MB[0][j][12*j:12*j+4,:]-gL*beta[0]).row_join(
               det[1]*MB[1][j][12*j:12*j+4,:]-gR*beta[1])
            F=[s.expand(S.extract(a,b).det(method='domain-ge'))
               for a in combinations(range(4),3) for b in combinations(range(4),3)]
            F += [tn,v*det[0]*det[1]-1]
            factors=None
            for k in range(4):
                sub={r:0 for r in HS[:k]};sub[HS[k]]=1
                ans=run([e.subs(sub) for e in F],(v,)+HS[k+1:],k==0)
                if k:
                    assert ans==['-1','0','A[1]=1']
                    continue
                assert ans[:2]==['0','12'] and len(ans)==6
                fs=[s.sympify(q.split('=',1)[1].replace('ii','I').replace('^','**')) for q in ans[2:]]
                p=s.Poly(fs[0],w,domain=Q).monic()
                assert p.degree()==12 and p.gcd(p.diff()).is_one
                hraw=[1,y-fs[2]/fs[2].coeff(y),z-fs[1]/fs[1].coeff(z),w]
                factors=p.factor_list()[1]
                assert sorted((f.degree(),m) for f,m in factors)==[(2,1),(2,1),(4,1),(4,1)]
            tests=[pairtest(hraw,f,axis,j,J) for f,m in factors]
            out.append(dict(nonzero_response_side=axis,enlarged_slot=j,boundary_charts_unit=3,
                            interior_length=12,fields=tests))
    print(json.dumps(dict(inputs=[dh,split,both],scope="both off-sign response axes on TN-present (2,2), middle rank two",
                          cases=out),indent=2))


if __name__=='__main__':
    main()
