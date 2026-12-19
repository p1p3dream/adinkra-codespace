"""Exact obstruction on the full visible four-plane TN chart with middle probe rank one."""
import json
from itertools import combinations
import sympy as s
from p05_doublet_carrier_spin4_complement_extended16 import bind,mf
from p05_doublet_carrier_spin4_returns import da,read
from p05_six_silent_one_form_exact import dm


def main():
    z,zh=read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json',
              '944da58d4f8b5afccd6321b796ba673a223e4b7d1aecd9769c40104e5d1a656f')
    _,ah=read('six-rank-four-tn-probe-atlas-20261202.json',
              '400b57f2fd0de1a925d27e1add136810051fa2a8594070ed4826df04d5550049')
    sf,T,N,refs=bind(); F=T*N; cases=[]
    p=65537; ii=256
    assert s.isprime(p) and ii**2%p==p-1
    def reduction(v):
        a,b=v.as_real_imag()
        def rat(x):
            n,d=map(int,x.as_numer_denom())
            return n*pow(d,-1,p)%p
        return (rat(a)+ii*rat(b))%p
    for side,d in zip(sf,z['cases']):
        A,B=[mf(6,4,x) for x in d['outer_maps']]
        X,Y=[mf(4,2,x) for x in d['intersection_preimage_basis']]
        K=[(A*X[:,j:j+1]).hstack(A*Y[:,j:j+1],B*X[:,j:j+1]).to_Matrix() for j in (0,1)]
        P=A.vstack(B).transpose().nullspace(divide_last=True).to_Matrix()
        assert P.shape==(8,12)
        G=[P*s.diag(k,k) for k in K]
        # (r0*x+r1*y)(G0*x+G1*y)=0, coefficient by coefficient.
        system=G[0].row_join(G[1]).row_join(s.zeros(8,6)).col_join(
            s.zeros(8,6).row_join(G[0]).row_join(G[1]))
        basis=dm(system.T).nullspace(divide_last=True).to_Matrix()
        assert basis.shape==(4,16)
        R=[dm(basis[:,8*j:8*j+8]*P) for j in (0,1)]
        assert all((v*A.vstack(B)).is_zero_matrix for v in R)
        k=[a*F for a in side['K']]; S=side['Si']
        G11=(da(k[1])*S*k[1]).scalarmul(s.Rational(1,2))
        H02=-da(k[0])*S*k[2]
        H=(G11-da(k[0])*S*k[0]).hstack(H02).vstack(da(H02).hstack(G11-da(k[2])*S*k[2]))
        triples=list(combinations(range(4),3))
        evals=[]
        for a in range(4):
            for b in range(4):
                M=(R[0]+R[1].scalarmul(a))*H*da(R[0]+R[1].scalarmul(b))
                evals.append([reduction(M.domain.to_sympy(M.extract(ix,jx).det()))
                              for ix in triples for jx in triples])
        det=int(s.Matrix(evals).det(method='domain-ge'))%p
        assert det
        cases.append(dict(side=d['isotype'],evaluation_matrix_mod_p=evals,det_mod_p=det))
    print(json.dumps(dict(inputs=[zh,ah],baseline=refs,prime=p,i_mod_p=ii,
                          grid=list(range(4)),cases=cases),indent=2))

if __name__=='__main__': main()
