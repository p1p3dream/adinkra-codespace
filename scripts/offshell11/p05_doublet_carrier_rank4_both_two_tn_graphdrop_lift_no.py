"""Close singular graph-stack TN-present lifts over the finite graph-drop atlas."""
from itertools import combinations
import json
import sys

import sympy as s
from sympy.polys.matrices import DomainMatrix

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import MB,Bmat,Hn,Dlt,mu
from p05_doublet_carrier_spin4_returns import read

sys.set_int_max_str_digits(0)
b=s.Symbol('b')
Q=s.QQ_I
OUTER=[0,1,2,3,12,13,14,15]
SPECIAL={0:[(101,10,8),(101,10,81),(109,33,17)],
         1:[(101,10,5),(101,10,38),(109,33,77)]}


def main():
    at,ah=read('p05_doublet_carrier_rank4_both_two_tn_graphdrop_atlas-20261202.json',
               '177c53dcc3110abbe288b41e99e6c944827f3f50084d43c97e2202c70a8355b2')
    _,lower=read('p05_doublet_carrier_rank4_both_two_tn_offsign_split_no-20261202.json',
                 'd657e8d975e2d1e276b13444c1d89169d7542d55baf5095aedbd9efdccff46d7')
    _,upper=read('p05_doublet_carrier_rank4_both_two_tn_double_slot_glue-20261202.json',
                 '6f8773e9d735cbfa6ebcb5314c9e6fe29c3e416920aaf3a3417fe8acb821eb6f')
    assert at['double_drop_empty'] and at['rank_zero_either_empty']
    assert mu==-s.eye(2)
    assert all(Hn[0][j]==Hn[1][1-j] and Dlt[0][j]==Dlt[1][1-j] for j in (0,1))
    J=Bmat[0][OUTER,:].row_join(Bmat[1][OUTER,:]).inv()
    tests=[]
    for case in at['cases']:
        side=case['rank_drop_side']
        hpol=[s.Poly(s.sympify(k),b,domain=Q) for k in case['line_coordinates']]
        f=s.Poly(s.sympify(case['ratio_eliminant']),b,domain=Q).monic()
        factors=f.factor_list()[1]
        assert [(g.degree(),m) for g,m in factors]==[(6,1),(6,1),(12,1)]
        for ix,((g,m),(p,ii,r)) in enumerate(zip(factors,SPECIAL[side])):
            assert s.isprime(p) and ii*ii%p==p-1 and g.is_irreducible
            def red(e):
                aa,bb=s.sympify(e).as_real_imag()
                def rat(x):
                    n,d=map(int,x.as_numer_denom())
                    return n*pow(d,-1,p)%p
                return (rat(aa)+ii*rat(bb))%p
            def co(M):return M.applyfunc(red)
            def pv(f):return s.Poly.from_list(list(map(red,f.all_coeffs())),b,modulus=p)
            def dm(M):return DomainMatrix.from_Matrix(M).convert_to(s.GF(p))
            def det(M):return int(dm(M).det())%p
            def minor(M):
                _,cs=dm(M).rref()
                _,rs=dm(M[:,list(cs)].T).rref()
                return rs,cs,det(M.extract(rs,cs))
            def lk(M):
                rr,pc=dm(M.T).rref();rr=rr.to_Matrix()
                fr=[j for j in range(M.rows) if j not in pc];U=s.zeros(len(fr),M.rows)
                for i,j in enumerate(fr):
                    U[i,j]=1
                    for k,l in enumerate(pc):U[i,l]=-rr[k,j]%p
                assert ((U*M)%p).is_zero_matrix
                return U
            gf=pv(g)
            assert gf.eval(r)%p==0 and gf.diff().eval(r)%p
            h=s.Matrix([[int(pv(e).eval(r))%p for e in hpol]])
            assert h[0]==1
            w=h.row_join(r*h)*co(J)%p
            W=s.zeros(1,16)
            for j,k in enumerate(OUTER):W[0,k]=w[0,j]
            graph=[];middle=[]
            for i in (0,1):
                graph.append(W[:,2*i:2*i+2].col_join(W[:,12+2*i:12+2*i+2]))
                middle.append((W*co(MB[i][0])).col_join(W*co(MB[i][1]))%p)
            assert dm(graph[side]).rank()==1 and dm(graph[1-side]).rank()==2
            gd=graph[side]
            ri,ci=next((i,j) for i in range(2) for j in range(2) if gd[i,j])
            d0=int(gd[ri,ci])
            beta=[s.zeros(2),s.zeros(2)]
            beta[side][ci,:]=middle[side][ri,:]*pow(d0,-1,p)%p
            beta[1-side]=graph[1-side].inv_mod(p)*middle[1-side]%p
            assert all(((g*b-y)%p).is_zero_matrix for g,b,y in zip(graph,beta,middle))
            perp=s.Matrix([-gd[ri,1],gd[ri,0]])
            gl=[s.eye(2).col_join(s.zeros(2)),s.zeros(2).col_join(s.eye(2))]
            quotient=lk(h.T).T
            assert quotient.shape==(4,3)
            slots=[]
            for j in (0,1):
                left,right=[(co(MB[i][j][12*j:12*j+4,:])-gl[i]*beta[i])%p for i in (0,1)]
                S=left.row_join(right)
                S1=S.copy();S2=S.copy()
                S1[:,2*side:2*side+2]-=gl[side]*perp*s.Matrix([[1,0]])
                S2[:,2*side:2*side+2]-=gl[side]*perp*s.Matrix([[0,1]])
                rows=[]
                for rr in combinations(range(4),3):
                    for cc in combinations(range(4),3):
                        c=det(S.extract(rr,cc))
                        rows.append([(det(S1.extract(rr,cc))-c)%p,(det(S2.extract(rr,cc))-c)%p,-c])
                M=s.Matrix(rows)
                rs,cs,d1=minor(M[:,:2])
                assert len(rs)==2 and cs==(0,1) and d1
                z=M.extract(rs,cs).inv_mod(p)*M[list(rs),2:3]%p
                assert ((M[:,:2]*z-M[:,2:3])%p).is_zero_matrix
                S[:,2*side:2*side+2]-=gl[side]*perp*z.T
                S%=p
                ss,sc,d2=minor(S)
                assert len(ss)==2 and d2
                U=lk(S)
                idx=OUTER[4*j:4*j+4]
                F=U*co(Bmat[0][idx,:])*quotient%p
                G=U*co(Bmat[1][idx,:])*quotient%p
                paired=[]
                for r0 in (0,1):
                    l=w[:,4*r0:4*r0+2]
                    r1=w[:,4*(1-r0)+2:4*(1-r0)+4]
                    paired.append(s.Matrix.hstack(*[(F*l[0,k]+G*r1[0,k]).T for k in (0,1)]))
                pr,pc,d3=minor(s.Matrix.vstack(*paired))
                assert len(pr)==4 and d3
                slots.append(dict(slot=j,profile_update_minor=[rs,cs,d1],
                                  slot_rank_minor=[ss,sc,d2],paired_transverse_minor=[pr,pc,d3]))
            tests.append(dict(rank_drop_side=side,field_index=ix,field_degree=g.degree(),
                              prime=p,i_image=ii,ratio_image=r,rank_one_graph_pivot=[ri,ci,d0],
                              full_graph_det=det(graph[1-side]),slots=slots))
    print(json.dumps(dict(inputs=[ah,lower,upper],cases=tests),indent=2))


if __name__=='__main__':
    main()
