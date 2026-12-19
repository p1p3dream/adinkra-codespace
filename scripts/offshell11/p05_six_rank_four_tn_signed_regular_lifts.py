"""Finite TN-lift atlas on the signed regular stratum, before the shared metric."""
from itertools import combinations
import json
import subprocess

import sympy as s
from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import (
    A,B,MB,Bmat,Hn,Dlt,ch,rh,th,mu,read
)

OUT=[0,1,2,3,12,13,14,15]
hs=s.symbols('h0:4')
h=s.Matrix([hs])
N=s.Matrix.hstack(*A.row_join(B).nullspace())


def export(z):
    f=s.Poly(z,*hs,domain=s.QQ_I)
    if f.is_zero:
        return '0'
    terms=[]
    for m,c in f.monic().terms():
        re,im=c.as_real_imag()
        terms.append('('+str(re)+'+('+str(im)+')*ii)'+''.join('*'+str(x)+'^'+str(n) for x,n in zip(hs,m) if n))
    return '+'.join(terms)


def solve(sign):
    J=Bmat[0][OUT,:].row_join(Bmat[1][OUT,:]).inv()
    w=h.row_join(sign*h)*J
    g=w[:,:2].col_join(w[:,4:6])
    det=g.det()
    m=(w*MB[0][0][OUT,:]).col_join(w*MB[0][1][OUT,:])
    # Signed rows give exactly the same middle profile equations on the right.
    gr=(w[:,2:4]*mu.inv()).col_join(w[:,6:8]*mu.inv())
    mr=(w*MB[1][0][OUT,:]).col_join(w*MB[1][1][OUT,:])
    assert (gr-sign*g[[1,0],:]).applyfunc(s.expand).is_zero_matrix
    assert (mr-sign*m[[1,0],:]).applyfunc(s.expand).is_zero_matrix
    for j in (0,1):
        assert Hn[0][j]==Hn[1][1-j] and Dlt[0][j]==Dlt[1][1-j]
    def baseline(ids):
        return Hn[0][0][ids,:].row_join(Hn[0][1][ids,:])*N
    L=(h*N[:4,:]).col_join(h*N[4:,:])
    assert N[:4,:].row_join(N[4:,:]).rank()==4
    R=L.col_join(w*baseline(OUT)).col_join(det*baseline([4,5])+g.adjugate()*m*Dlt[0][0].row_join(Dlt[0][1])*N)
    eq=[R[[i,j],:].det(method='domain-ge') for i,j in combinations(range(5),2)]
    code='ring S=(0,ii),(h0,h1,h2,h3),dp; minpoly=ii^2+1; option(redSB); LIB "elim.lib";\n'
    code+='ideal X='+','.join(map(export,eq))+'; ideal Z=std(sat(X,ideal('+export(det)+')));\n'
    code+='ideal B=std(Z+ideal(h0)); dim(B); ideal T=std(Z+ideal(h0-1)); dim(T); vdim(T);\n'
    code+='ring F=(0,ii),(h0,h1,h2,h3),lp; minpoly=ii^2+1; ideal W=fglm(S,T); W; quit;'
    out=subprocess.run(['Singular','-q'],input=code,text=True,capture_output=True,check=True)
    lines=out.stdout.splitlines()
    assert not out.stderr.strip() and lines[:3]==['0','0','4'] and len(lines)==7,lines
    eq=[s.sympify(l.split('=',1)[1].replace('^','**').replace('ii','I')) for l in lines[3:]]
    z=hs[3]
    pol=s.Poly(eq[0],z,domain=s.QQ_I).monic()
    assert pol.degree()==4 and pol.is_irreducible
    response=[1,None,None,z]
    for j,row in zip([2,1],eq[1:3]):
        response[j]=s.cancel(hs[j]-row/row.coeff(hs[j]))
        assert response[j].free_symbols <= {z}
    assert eq[3]==hs[0]-1
    def val(f):
        return s.Poly(f.subs(dict(zip(hs,response)),simultaneous=True),z,domain=s.QQ_I).rem(pol)
    assert not val(det).is_zero
    assert not val(hs[0]*hs[3]-hs[1]*hs[2]).is_zero
    return dict(sign=sign,variable=str(z),quartic=str(pol.as_expr()),response=list(map(str,response)),
                affine_degree=4,response_matrix_rank=1,tn_join_rank=7)


if __name__=='__main__':
    _,sh=read('p05_doublet_carrier_rank4_both_two_tn_present_signed_gate-20261202.json',
              '987c2825033a3c24dcd7fc38064b16f7ab065ec59e54218e1a99200c4d95e9a3')
    print(json.dumps(dict(inputs=[sh,ch,rh,th],scope='signed glued rank-two graphs on w; pure physical middle transverse generators',
                          cases=[solve(sign) for sign in (1,-1)]),indent=2))
