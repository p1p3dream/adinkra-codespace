"""Exact simultaneous large-slot profiles force glued middle offsets."""
from itertools import combinations
import json
import subprocess

import sympy as s

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import MB,mu,ch,rh
from p05_doublet_carrier_spin4_returns import read


def main():
    _,gate=read('p05_doublet_carrier_rank4_both_two_tn_present_signed_gate-20261202.json',
                '987c2825033a3c24dcd7fc38064b16f7ab065ec59e54218e1a99200c4d95e9a3')
    assert mu==-s.eye(2)
    vs=s.symbols('a b c d e f g h')
    betaL,betaR=s.Matrix(2,2,vs[:4]),s.Matrix(2,2,vs[4:])
    L=s.eye(2).col_join(s.zeros(2))
    R=s.zeros(2).col_join(s.eye(2))
    polys=[]
    for j in (0,1):
        C=(MB[0][j][12*j:12*j+4,:]-L*betaL).row_join(MB[1][j][12*j:12*j+4,:]-R*betaR)
        for ri in combinations(range(4),3):
            for ci in combinations(range(4),3):
                p=s.Poly(C.extract(ri,ci).det(method='domain-ge'),*vs,domain=s.QQ).clear_denoms()[1]
                polys.append(str(p.as_expr()).replace('**','^'))
    assert len(polys)==32
    src=('ring R=0,('+','.join(map(str,vs))+'),dp;\nideal J='+','.join(polys)
         +';\nideal A=std(J); dim(A); vdim(A);\n'
         +''.join('reduce('+str(e)+',A);\n' for e in betaL-mu*betaR)+'quit;\n')
    out=subprocess.run(['Singular','-q'],input=src,text=True,capture_output=True,check=True)
    assert not out.stderr.strip() and out.stdout.splitlines()==['0','6','0','0','0','0'],out.stdout
    print(json.dumps(dict(inputs=[ch,rh,gate],coefficient_field='QQ',
                          number_of_minors=len(polys),affine_dimension=0,quotient_length=6,
                          glue_remainders=[0,0,0,0]),indent=2))


if __name__=='__main__':
    main()
