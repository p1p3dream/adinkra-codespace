"""Verify and compress the affine maps into seven pairs of output columns."""
from pathlib import Path
import argparse
import json
from hashlib import sha256
from p05_doublet_carrier_spin4_complement_extended16 import mf, entries
from p05_doublet_carrier_spin4_returns import read
from p05_doublet_gauge_spin32 import s


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out', type=Path, required=True)
    args=ap.parse_args()
    receipt,rh=read('p05_doublet_carrier_spin4_complement_plane_atlas-20261202.json',
                    '48e7c36f193146561555c21edac6b7015c4da5a6d2e80d2e35f1aa5fa2a9862b')
    raw,mh=read('p05_doublet_carrier_spin4_complement_plane_atlas_matrix-20261202.json',
                receipt['certificate_matrix_sha256'])
    data=[]
    for b in raw['block_data']:
        fc=mf(196,32,b['chiral_map_196x32'])
        fk=mf(196,24,b['invisible_map_196x24'])
        z=mf(196,1,b['Z0'])
        I=fc.domain.from_sympy(s.I)
        R=[list(range(p,196,2)) for p in (0,1)]
        A=fc.extract(R[0],list(range(0,32,4)))
        B=fk.extract(R[0],list(range(6)))
        for p in (0,1):
            cc=list(range(2*p,32,4))
            kk=list(range(6*p,6*p+6))
            for offset,fac in ((0,1),(1,I)):
                assert fc.extract(R[p],[i+offset for i in cc])==A.scalarmul(fac)
            for offset,fac in ((0,1),(12,-I)):
                assert fk.extract(R[p],[i+offset for i in kk])==B.scalarmul(fac)
            assert fc.extract(R[p],[j for j in range(32) if j%4//2!=p]).is_zero_matrix
            assert fk.extract(R[p],[j for j in range(24) if j%12//6!=p]).is_zero_matrix
        base=z.extract(R[0],[0]).hstack(z.extract(R[1],[0]))
        data.append(dict(isotype=b['isotype'],chiral_98_by_8=entries(A),invisible_98_by_6=entries(B),
                         two_rhs_bases_98_by_2=entries(base)))
    out=dict(atlas_receipt=rh,atlas_matrix=mh,blocks=data,
             formula='For parity p, vec(Zp)=base_p+A*c_p+B*P*conj(v_p)^T, with c_p complex length 8 and v_p a complex row length 2. Use the identical block operator L(P) on both 14x7 rectangles. Left coefficient matrix (L tensor I7)[A,BP] has shape 42x10 complex; solve it for both target columns. Outer-only: 28x10. The two sets of linear unknowns are independent, the plane and coefficient matrix are common.')
    blob=(json.dumps(out,separators=(',',':'))+'\n').encode()
    args.out.write_bytes(blob)
    print(sha256(blob).hexdigest())


if __name__=='__main__':
    main()
