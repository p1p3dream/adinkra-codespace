"""Bind the entire local 22-square as a linear function of the unrestricted Hermitian high block."""
import json
import sympy as s
from p05_doublet_carrier_spin4_complement_extended16 import TYPES,bind,mf
from p05_doublet_carrier_spin4_returns import da,read,zeros
from p05_six_silent_one_form_exact import dm

def main():
    sf,T,N,refs=bind()
    r,rh=read('p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json',
              '1fb67f5a2a54c82559d23c748ca9128818185865b7e38fe03ab13c9e687b563c')
    raw,mh=read('p05_doublet_carrier_spin4_complement_joint_transfer_matrix-20261202.json',
                refs['joint_transfer_matrix_sha256'])
    three,th=read('six-rank-four-visible-three-no-20261202.json',
                  '90305de2f21c754b49ffdfb385f8045c94b5670d012d0a39302e8f72b5b20648')
    out=[]
    for side,case,ty in zip(sf,r['individual'],TYPES):
        rows=side['rows']; ext=sorted(set(range(30))-set(rows))
        probe=mf(14,6,case['chiral_free_probes']); rr=range(22)
        W=s.zeros(30,22)
        for j,i in enumerate(rows): W[i,j]=1
        for j,i in enumerate(ext): W[i,16:]=probe.to_Matrix()[j,:]
        W=dm(W)
        H0=da(W)*mf(30,30,raw['blocks'][ty]['base'])*W
        assert H0.rank()==14
        K=[]
        I=case['invisible_rows']; other=sorted({0,1,18,19}-set(I))
        C=[mf(3,14,x)*probe for x in case['visible_invisible_factor_coefficients']]
        for j,weight in enumerate((4,2,4)):
            # Minus sign gives the positive visible/invisible cross coefficient.
            tail=s.zeros(6,20)
            for k,idx in enumerate(I):
                tail[:,idx]=-da(C[k].extract([j],range(6))).to_Matrix()/weight
            M=side['K'][j].vstack(side['Z'][j],dm(tail))
            assert M.extract(rr,other).is_zero_matrix
            K.append(M)
        expected={}
        for i in range(20):
            for j in range(20):
                M=zeros(22,22)
                for a,weight in zip(K,(4,2,4)):
                    M-= (a.extract(rr,[i])*da(a.extract(rr,[j]))).scalarmul(weight)
                expected[296+20*i+j]=M
        cells={}
        for ij,col,val in raw['blocks'][ty]['transfer']:
            key=raw['selected_high_rows'][col]
            if 288<=key<296: continue  # two forbidden high blocks fixed to zero
            i,j=divmod(ij,30); cells.setdefault(key,{})[i,j]=s.sympify(val)
        for key in set(cells)|set(expected):
            literal=da(W)*dm(s.SparseMatrix(30,30,cells.get(key,{})))*W
            assert literal==expected.get(key,zeros(22,22)), (ty,key)
        out.append(dict(side=ty,high_matrix_units=400,baseline_rank=H0.rank(),active_coordinates=I,
                        absent_invisible_coordinates=other))
    print(json.dumps(dict(inputs=[rh,mh,th],sides=out,
                          result='No total rank four with visible compression rank two and one off-image direction at the fixed c=0 returns.'),indent=2))

if __name__=='__main__': main()
