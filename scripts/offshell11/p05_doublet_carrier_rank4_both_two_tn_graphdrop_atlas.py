"""Exact graph-stack drop atlas on the TN-present rank-four chart."""
from itertools import combinations, product
import json
import subprocess

import sympy as s

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import Bmat,A,B,MB,ch,rh,th
from p05_doublet_carrier_spin4_returns import read

x,y,z,w,a,b=s.symbols('x y z w a b')
H=(x,y,z,w)
R=(a,b)
Q=s.QQ_I
OUTER=[0,1,2,3,12,13,14,15]


def run(fs,V,lex=False):
    def ser(v):
        p=s.Poly(v,*V,domain=Q).clear_denoms()[1].as_expr()
        return str(p).replace('**','^').replace('I','ii')
    src=('ring S=(0,ii),('+','.join(map(str,V))+'),dp;\nminpoly=ii^2+1;\n'
         +'ideal J='+','.join(map(ser,fs))+';\n'
         +'option(redSB); ideal A=std(J); dim(A); vdim(A); size(A);\n')
    if lex:
        src+='ring T=(0,ii),(y,z,w,b),lp; minpoly=ii^2+1; ideal L=fglm(S,A); L;\n'
    out=subprocess.run(['Singular','-q'],input=src+'quit;\n',text=True,capture_output=True,check=True)
    assert '?' not in out.stdout and not out.stderr.strip(), (out.stdout,out.stderr)
    return out.stdout.splitlines()


def main():
    _,sig=read('p05_doublet_carrier_rank4_both_two_tn_present_signed_exceptions_no-20261202.json',
               'd6e0ba22f672a5556251821acf5edb401d844c7ed91271b69095254c3fb89117')
    h=s.Matrix([H])
    J=Bmat[0][OUTER,:].row_join(Bmat[1][OUTER,:]).inv()
    E=(a*h).row_join(b*h)*J
    N=s.Matrix.hstack(*A.row_join(B).nullspace())
    tn=s.expand((h*N[:4,:]).col_join(h*N[4:,:]).det())
    stacks=[]
    for k in (0,1):
        stack=(E[:,2*k:2*k+2].row_join(E*MB[k][0][OUTER,:])
               .col_join(E[:,4+2*k:6+2*k].row_join(E*MB[k][1][OUTER,:])))
        stacks.append(stack.applyfunc(s.expand))
    minors=[[s.expand(m[:,list(i)].det()) for i in combinations(range(4),2)] for m in stacks]
    out=[]
    for side,fs in enumerate(minors):
        fs=[tn]+fs
        charts=[]
        for i,j in product(range(4),range(2)):
            sub={v:0 for v in H[:i]+R[:j]}
            sub[H[i]]=sub[R[j]]=1
            V=H[i+1:]+R[j+1:] or (s.Symbol('dummy'),)
            ans=run([e.subs(sub) for e in fs],V,lex=(i,j)==(0,0))
            if (i,j)!=(0,0):
                assert ans==['-1','0','1']
                charts.append([i,j])
                continue
            assert ans[:2]==['0','24'] and len(ans)==7
            q=[s.sympify(v.split('=',1)[1].replace('ii','I').replace('^','**')) for v in ans[3:]]
            p=s.Poly(q[0],b,domain=Q).monic()
            assert p.degree()==24 and p.gcd(p.diff()).is_one and p.eval(1)!=0 and p.eval(-1)!=0
            def rem(e):return s.Poly(e,b,domain=Q).rem(p).as_expr()
            hh=[rem(v-f/f.coeff(v)) for v,f in zip((w,z,y),q[1:])]
            h1,h2,h3=hh[::-1]
            assert all(not e.has(y,z,w) for e in (h1,h2,h3))
        out.append(dict(rank_drop_side=side,boundary_unit_charts=charts,affine_length=24,
                        ratio_eliminant=str(p.as_expr()),line_coordinates=['1',str(h1),str(h2),str(h3)]))
    for fs in (minors[0]+minors[1],list(stacks[0]),list(stacks[1])):
        ans=run([p.subs({x:1,a:1}) for p in [tn]+fs],(y,z,w,b))
        assert ans==['-1','0','1']
    print(json.dumps(dict(inputs=[ch,rh,th,sig],cases=out,double_drop_empty=True,rank_zero_either_empty=True),indent=2))


if __name__=='__main__':
    main()
