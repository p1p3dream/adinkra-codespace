#!/usr/bin/env python3
"""Check the exact gauge separator relation on the sealed row basis."""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from itertools import combinations
import json

from p06_selector_n1_128_right128_total768_highest import exact_kernel
from p05_full32_cartan_boundary_minor import determinant

def assemble(col, w):
    return {i:{j:c for j,c in enumerate(row[:col]+row[-1:]) if c}
            for i,row in enumerate(w)}

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('map_receipt',type=Path)
    p.add_argument('membership_rows',type=Path)
    a=p.parse_args()
    m=a.map_receipt.read_bytes()
    b=a.membership_rows.read_bytes()
    M=json.loads(m)
    assert M['ideal_cubic_rank']==1408 and M['checked_exact_pinned_null_coefficient_contraction_ranks']==[288,288]
    j=json.loads(b)
    assert j['decision']=='full reduced row system feasible'
    assert j['quadratic_count_three_kernel']==6
    assert j['compact_coefficient_dual_orbit_rank']==M['ideal_cubic_rank']
    assert j['fixed_weight_scalar_raw_readout_counts']['3']==8512
    assert j['full_nonzero_rows']==6
    v=[list(map(F,r)) for r in j['matrix_rows']]
    rank,ker=exact_kernel(assemble(6,v),7)
    assert rank==6 and len(ker)==1 and ker[0][-1]
    u=[-F(c,ker[0][-1]) for c in ker[0][:-1]]
    assert all(sum(c*d for c,d in zip(u,row[:6]))==row[-1] for row in v)
    det=determinant([row[:6] for row in v])
    assert det
    w=next((x,determinant([[v[i][k] for k in range(5)] for i in x]))
           for x in combinations(range(6),5)
           if determinant([[v[i][k] for k in range(5)] for i in x]))
    assert not u[-1]
    print(json.dumps(dict(schema='p05-cartan-pinned-wave-integral-relation-v1',
                     map_receipt_sha256=sha256(m).hexdigest(),membership_rows_sha256=sha256(b).hexdigest(),
                     gauge_only_minor=str(det),first_five_pivot_rows=w[0],
                     first_five_minor=str(w[1]),gauge_only_coefficients=list(map(str,u)),
                     basis_substitution_matches=True,no_pole_coefficients_used=True,
                     conclusion='The distinguished wave lies in the pinned saturated kernel subobject.',
                     lift='w = X-d0*b-sum_j c_j*d0*a_j lies in ker i_k; lift as w-delta*h with i_p*h=i_ell*w.'),
                     sort_keys=True,indent=2))

if __name__=='__main__':
    main()
