#!/usr/bin/env python3
"""First regular contraction block of the reflected one-gauge 85 system."""
from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
from time import monotonic
import json

import p05_full32_cartan_85_joint_poles as J

S,W,L,B,cl,M=J.S,J.W,J.L,J.B,J.cl,J.M
P=J.P


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    assert not a.out.exists()
    ts=monotonic()
    p=(P/'p05_full32_cartan_85_joint_poles-20261204.json').read_bytes()
    old=json.loads(p)
    assert old['completed_pole_chart'] and old['pole_rank']==6
    eta=old['exact_negative_parameter_kernel']
    assert len(eta)==2 and old['raw_order_minus_one_row_reads']==8512
    meter=S.Meter()
    meter.stage='count-five r3 compact gravitational coordinates'
    original,profile=S.compact_values(5,3,meter)
    U=[{(r,u,S.C.mask_word(m)):c for (r,u,m),c in a.items()} for a in original]
    restrict=[L.spec(3,v) for v in U]
    rk,ker=cl.exact_kernel(B.matrix(restrict),len(U))
    assert len(U)==5 and rk==1 and len(ker)==4
    xv=[L.lin(c,U) for c in ker]
    assert all(not L.spec(3,v) for v in xv)
    p1,p3,hs=J.poles()
    tv=[L.lin(v,p3) for v in eta]
    f=M.Coefficients()
    cw,nodes,orb=W.orbit(f)
    con=W.target_rows(f,cw,orb)
    X,T=J.Reader(nodes,xv),J.Reader(nodes,tv)
    E0=M.Echelon()
    kept=[]
    total=0
    allcount=0
    try:
        for k,u,m,r,ev in J.rows(con[1],5,3):
            total+=1
            h=X.ev(ev,u,m,r)
            if k in con[6]:
                ((rr,w),vv)=con[6][k]
                if rr==1:
                    # x - delta^-1*t1, b=-2*(word 6/2).
                    g=[2*x for x in T.ev(vv,u,m,rr)]
                else:
                    g=[F(0),F(0)]
            else:
                g=[F(0),F(0)]
            if h+g!=[0]*6:
                allcount+=1
            J.pivot_save(kept,E0,h+g,(k,u,m,r))
    except S.C.Stop as e:
        meter.stage=e.args[0]
    m={i:{j:F(v) for j,v in enumerate(row) if F(v)} for i,(key,row) in enumerate(kept)}
    rank,kernel=cl.exact_kernel(m,6)
    prior=json.loads((P/'p05_full32_cartan_even_constant_section-20261204.json').read_bytes())
    d=dict(schema='p05-85-order-zero-first-block-v1',pole_receipt=sha256(p).hexdigest(),
           count_five_x_r3_profile=profile,genuine_ideal_source_dim=4,restriction_rank=rk,
           meaning='complete order zero on target slice from i_k of regular bidegree 3',
           same_target_irreps_have_bidegree1_lower_pole_contributions=True,
           complete_chart=not isinstance(meter.stage,tuple),rows_read=total,nonzero_rows=allcount,rank=rank,
           joint_columns=['x5,r3[0]','x5,r3[1]','x5,r3[2]','x5,r3[3]','pole_kernel[0]','pole_kernel[1]'],
           pivot_matrix=kept,kernel=kernel,regular_selected_field_basis=[M.packed(v) for v in xv],
           relative_survives=[sum(v[i+4]*eta[i][0] for i in range(2)) for v in kernel],
           after_this_partial_block_unknown_upper=old['after_exact_negative_pole_constraints_upper']-rank,
           actual_ay_named_row=prior['constant_coefficient'],ad_target_full_augmentation_not_done=True,
           no_target_reprobe=True,work=meter.work+X.work+T.work,elapsed=monotonic()-ts)
    assert d['work']<S.CAP
    a.out.write_text(json.dumps(d,indent=2,sort_keys=True)+'\n')

if __name__=='__main__':
    main()
