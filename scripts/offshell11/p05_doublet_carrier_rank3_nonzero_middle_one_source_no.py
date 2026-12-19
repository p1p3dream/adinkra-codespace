"""Exclude rank-one source span on either side of the last aligned rank-three chart."""
import argparse
from hashlib import sha256
import json
from itertools import combinations
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import TYPES, bind, entries, mf
from p05_doublet_carrier_spin4_complement_rank4 import flatten
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import s
from p05_six_silent_one_form_exact import dm


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    r,rh=read('p05_doublet_carrier_rank3_middle_zero_lift_no-20261202.json',
              'c1bfec98d171c7c7c7c56e934b72a49b49dcc8b0bf40987031cbc430fcb945c9')
    c,ch=read('p05_doublet_carrier_rank3_cross_pencil-20261202.json')
    w,wh=read('p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json',c['matrix_sha256'])
    sf,_,_,refs=bind()
    D=[mf(16,6,d['mismatch_adjoint_join']) for d in w['individual']]
    y=s.symbols('y:6')
    params=[s.Rational(4559358536,6150054129),-s.Rational(1058495921,363157656)]
    x2=lambda a,b:a+s.I*(s.Rational(6541901815,6915502843)*y[4]+s.Rational(1143647780,6915502843)*b)
    x3=lambda a,b:a-s.I*(s.Rational(1031283964,6915502843)*y[4]+s.Rational(6835072375,6915502843)*b)
    cases=[]
    for i,d in enumerate(w['individual']):
        T=mf(16,16,d['invertible_constant_T0'])
        E=mf(18,16,d['inv_elimination_basis'])
        R=E*T.inv()
        Z=(E*T.inv()*D[i]).to_Matrix()
        g=s.Matrix(1,6,y)
        b0=s.diag(g,g,g)*Z
        polys=[b0.extract(rr,cc).det(method='domain-ge') for rr in combinations(range(3),2)
                for cc in combinations(range(6),2)]
        G=s.groebner(polys,*y,domain=s.QQ_I,order='grevlex')
        want=[y[0]**2,y[1]**2,y[5]*x2(y[2],y[5]),y[5]*x3(y[3],y[5]),
              (y[4]-params[0]*y[5])*(y[4]-params[1]*y[5])]
        assert all(not G.reduce(f)[1] for f in want)
        inf=s.groebner([f.subs(y[5],0) for f in polys],*y[:5],domain=s.QQ_I,order='grevlex')
        assert all(not inf.reduce(q**2)[1] for q in y[:5])
        reports=[]
        for p0 in params:
            Y=s.Matrix([[0,0,-(s.Rational(6541901815,6915502843)*p0+s.Rational(1143647780,6915502843))*s.I,
                         (s.Rational(1031283964,6915502843)*p0+s.Rational(6835072375,6915502843))*s.I,p0,1]])
            B=dm(s.diag(Y,Y,Y))*R
            K=B*D[i]
            assert K.rank()==1
            Q=K.transpose().nullspace(divide_last=True)*B
            assert Q.rank()==2 and (Q*D[i]).is_zero_matrix
            partner=Q*D[1-i]
            graph=partner.extract([0,1],[0,1]).vstack(
                *(partner.extract([0,1],[2*j,2*j+1]) for j in (1,2)))
            assert graph.rank()==1
            V=[K.extract(list(range(14)),list(range(2,18)))*da(Q) for K in sf[i]['K']]
            B0,B2=[da(V[j])*sf[i]['Si']*V[1] for j in (0,2)]
            assert B0.rank()==B2.rank()==1
            assert (da(V[0])*sf[i]['Si']*V[2]).is_zero_matrix
            H0,H2=[da(V[j])*sf[i]['Si']*V[j] for j in (0,2)]
            pp=[B.extract([0,1],[next(k for j,k in B.to_dok())]) for B in (B0,B2)]
            m0,m2=[flatten(a*da(a)) for a in pp]
            T0=m0.hstack(-m2)
            ip=list(T0.transpose().rref(method='GJ')[1])
            assert len(ip)==2
            diff=flatten(H2-H0)
            cv=T0.extract(ip,[0,1]).inv()*diff.extract(ip,[0])
            assert T0*cv==diff and all(not a.y and a.x<0 for a in cv.to_dok().values())
            assert cv.rank()==1 and len(cv.to_dok())==2
            reports.append(dict(probe_line=entries(dm(Y)),source_plane=entries(Q),
                                partner_original_graph=entries(graph),outer_cross_ranks=[1,0,1],
                                outer_self_coefficients=entries(cv),
                                diagonal_diff_rank_two=entries(diff)))
        cases.append(dict(isotype=TYPES[i],finite_reduced_basis=[str(q.as_expr()) for q in G.polys],
                          infinity_contains_all_coordinate_squares=True,cases=reports))
    out=dict(schema='p05-rank-three-aligned-middle-rankone-source-span-no-v1',
             prior_middle_zero_closure_sha256=rh,cross_pencil_sha256=ch,cross_matrix_sha256=wh,
             source=refs,cases=cases,
             conclusion='In aligned nonzero-middle (1,1), on each side the source covectors in the three-channel rank-one mismatch span at least two. All restricted core ranks excluded if this span is one on either side.',
             scope='Not an exclusion for source span two or three; same inverse metric used across outer channels in the obstruction.')
    v=(json.dumps(out,indent=2)+'\n').encode()
    a.out.write_bytes(v);print(sha256(v).hexdigest())


if __name__=='__main__':
    main()
