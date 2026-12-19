"""Literal split of the six chiral-free cross columns on the double-zero graph chart."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import TYPES, bind, entries, mf
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import s
from p05_six_silent_one_form_exact import dm


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    c,ch=read('p05_doublet_carrier_rank3_cross_pencil-20261202.json',
              '0ee7b10fbb2fe3ddd1b3070289f52cfe4ee15855f0082eec4013cf9e98bf4021')
    w,wh=read('p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json',c['matrix_sha256'])
    g,gh=read('p05_doublet_carrier_rank3_tn_outer_floor-20261202.json',
              '1907b3a33cddba836fadfeedb57a9514398bc2e36caeb36ed199a69ef3a41051')
    sf,T,N,_=bind()
    F=T*N; mid=[0,1]; out=[2,3,4,5]; data=[]
    for side,(d,ty,rec) in enumerate(zip(sf,TYPES,w['individual'])):
        probes=mf(14,6,rec['chiral_free_probes'])
        B=mf(16,6,rec['base_cross_probes'])
        B0=B.extract(list(range(14)),list(range(6)))
        graph=d['L'].extract([14,15],list(range(14)))
        assert B.extract([14,15],list(range(6)))==graph*B0
        V=[K*F for K in d['K']]
        for k,z in zip(V,d['Z']):
            assert z*F==graph*k
        T0=[da(K)*d['Si']*B0 for K in V]
        for k in (0,2):
            assert T0[k].extract(list(range(6)),mid).is_zero_matrix
        assert T0[1].extract(list(range(6)),out).is_zero_matrix
        coef=[mf(3,14,m)*probes for m in rec['visible_invisible_factor_coefficients']]
        for k,C in enumerate(coef):
            assert C.extract([0,2],mid).is_zero_matrix
            assert C.extract([1],out).is_zero_matrix
            assert C.extract([1],mid)==dm(s.SparseMatrix(1,2,{(0,k):s.I}))
        data.append(dict(isotype=ty,chiral_free_columns=entries(probes),
                         unit_return_blocks=[entries(A) for A in T0],
                         invisible_coefficients_before_metric_weights=[entries(A) for A in coef]))
    out=dict(schema='p05-rank-three-tn-cross-split-v1',source_cross_pencil_sha256=ch,
             source_cross_pencil_matrix_sha256=wh,tn_outer_floor_sha256=gh,
             sides=data,middle_probe_count=2,outer_probe_count=4,
             lower_bound='escape_rank >= rank(R_middle) + rank(R_outer) on six fixed chiral-free probes',
             middle_residual='N_middle^dagger (P^dagger T_middle + i Z/2)',
             no_middle_escape_when_middle_core_zero='Z = 2 i P^dagger T_middle',
             scope='double-zero mismatches at rank three only; separates escape types, not a branch-wide no-go')
    b=(json.dumps(out,indent=2)+'\n').encode();a.out.write_bytes(b);print(sha256(b).hexdigest())


if __name__=='__main__':
    main()
