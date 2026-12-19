"""Literal kernels and extension obstruction for the full-visible TN four-plane probe atlas."""
import json
from p05_doublet_carrier_spin4_complement_extended16 import mf
from p05_doublet_carrier_spin4_returns import read
import sympy as s

def main():
    z,zh=read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json',
              '944da58d4f8b5afccd6321b796ba673a223e4b7d1aecd9769c40104e5d1a656f')
    split,sh=read('p05_doublet_carrier_rank3_tn_cross_split-20261202.json',
                  'e5bf17b8d56422dea7ab1ec7c9e292b9a2bb807debdf7326ee7043bcbff20ffa')
    _,ph=read('six-rank-four-visible-three-no-20261202.json',
              '90305de2f21c754b49ffdfb385f8045c94b5670d012d0a39302e8f72b5b20648')
    cases=[]
    for d,e in zip(z['cases'],split['sides']):
        A,B=[mf(6,4,a).to_Matrix() for a in d['outer_maps']]
        X,Y=[mf(4,2,a).to_Matrix() for a in d['intersection_preimage_basis']]
        C=[mf(3,6,k).to_Matrix() for k in e['invisible_coefficients_before_metric_weights']]
        L,M=[s.Matrix.vstack(*[c[j,2:]/4 for c in C]) for j in (0,2)]
        assert A.rank()==B.rank()==4 and A.row_join(B).rank()==6
        assert A*X==B*Y and X.row_join(Y).det()!=0
        T=L*X-M*Y
        assert T.det()!=0
        # The common kernel of zL,zM is precisely two copies of ker(z).
        S=s.Matrix([[L[0,0],L[0,2]],[M[0,0],M[0,2]]])
        assert S.det() and all(F==s.Matrix.hstack(*(S[i,j]*s.eye(2) for j in range(2)))
                               for i,F in enumerate([L,M]))
        cases.append(dict(side=d['isotype'],intersection_join_det=str(X.row_join(Y).det()),
                          extension_matrix=[[str(a) for a in T.row(i)] for i in range(2)],
                          extension_det=str(T.det()),outer_channel_pattern_det=str(S.det())))
    print(json.dumps(dict(inputs=[zh,sh,ph],cases=cases),indent=2))

if __name__=='__main__': main()
