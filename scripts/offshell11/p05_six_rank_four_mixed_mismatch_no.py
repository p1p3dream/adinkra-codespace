"""Literal graph versus middle-probe transfer on both full-visible rank-four mixed pairs."""
import json
from p05_doublet_carrier_spin4_complement_extended16 import bind,mf,entries
from p05_doublet_carrier_spin4_returns import da,read
from p05_six_silent_one_form_exact import dm
from sympy import eye

def main():
    atlas,ah=read('p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json',
                  '5fc1aac3b3b4955a564d1d19f5376d439b73bed8ab7281f04026440a8c8ac59e')
    matrix,mh=read('p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json',
                   '1fb67f5a2a54c82559d23c748ca9128818185865b7e38fe03ab13c9e687b563c')
    _,hh=read('six-rank-four-tn-middle-one-no-20261202.json')
    line,lh=read('p05_doublet_carrier_rank3_middle_zero_line_atlas-20261202.json',
                 'e7238232554ac4ddacffda21127a6e83bdf8ef973ebfddafafc419ef883ee9ab')
    G=mf(16,16,atlas['coframe_inverse'])
    sf,_,_,_=bind(); cases=[]
    for i,(side,d) in enumerate(zip(sf,matrix['individual'])):
        P=mf(14,6,d['chiral_free_probes'])
        for coeff in d['visible_invisible_factor_coefficients']:
            C=mf(3,14,coeff)*P
            assert C.extract([0,2],[0,1]).is_zero_matrix
        base=mf(16,6,d['base_cross_probes']).extract(range(14),[0,1])
        graph=G*mf(16,6,d['mismatch_adjoint_join'])
        blocks=[]
        for j,slot in [(0,0),(2,12)]:
            block=G*da(side['K'][j].extract(range(14),range(2,18)))*side['Si']*base
            assert all(slot<=a<slot+4 for a,b in block.to_dok())
            ix=[slot+2*i,slot+2*i+1]
            gg=graph.extract(range(16),[2*j,2*j+1])
            assert all(a in ix for a,b in gg.to_dok()) and gg.extract(ix,[0,1])==dm(eye(2))
            blocks.append(block.extract(ix,[0,1]))
        H=blocks[0]-blocks[1]
        assert H.det() and line['mixed_mismatch_cases'][i]['infinity_rank']==2
        cases.append(dict(side=d['isotype'],difference=entries(H),inverse=entries(H.inv()),
                          determinant=str(H.domain.to_sympy(H.det()))))
    print(json.dumps(dict(inputs=[ah,mh,hh,lh],cases=cases),indent=2))

if __name__=='__main__': main()
