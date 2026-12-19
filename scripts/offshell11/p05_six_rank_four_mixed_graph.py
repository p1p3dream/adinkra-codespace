"""Rank-four preflight: the one off-image mixed direction has zero graph on active sides."""
import json
import sympy as s
from p05_doublet_carrier_spin4_complement_extended16 import bind,mf
from p05_doublet_carrier_spin4_returns import da,read

def main():
    sf,T,N,_=bind()
    tr,th=read('p05_doublet_carrier_rank3_cross_pencil-20261202.json',
               '0ee7b10fbb2fe3ddd1b3070289f52cfe4ee15855f0082eec4013cf9e98bf4021')
    mat,mh=read('p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json',tr['matrix_sha256'])
    z=s.symbols('z:2'); out=[]; graphs=[]
    for side,d in zip(sf,mat['individual']):
        P=mf(14,6,d['chiral_free_probes'])
        base=mf(16,6,d['base_cross_probes'])
        graph=side['L'].extract([14,15],range(14))
        assert base.extract([14,15],range(6))==graph*base.extract(range(14),range(6))
        C=[(mf(3,14,c)*P).to_Matrix() for c in d['visible_invisible_factor_coefficients']]
        Z=z[0]*C[0]+z[1]*C[1]
        dets=[]
        for j in (0,1):
            cols=[j,j+2,j+4]
            p=s.expand(Z[:,cols].det()); c=s.cancel(p/z[j]**3)
            assert c and not c.free_symbols
            dets.append(dict(columns=cols,determinant=str(p)))
        Q=[(graph*K-Y).extract([0,1],range(2,18)) for K,Y in zip(side['K'],side['Z'])]
        assert da(Q[0]).hstack(da(Q[1]),da(Q[2]))==mf(16,6,d['mismatch_adjoint_join'])
        S=Q[0].vstack(*Q[1:]); assert S.rank()==6
        graphs.append(S); out.append(dict(side=d['isotype'],invisible_pair=d['invisible_rows'],minors=dets))
    TN=(T*N).extract(range(2,18),range(6)); joined=graphs[0].vstack(graphs[1])
    assert TN.rank()==6 and joined.rank()==10 and (joined*TN).is_zero_matrix
    print(json.dumps(dict(inputs=[th,mh],cases=out,one_active_kernel_dimension=10,
                          two_active_kernel_dimension=6,field='Q(i)'),indent=2))

if __name__=='__main__': main()
