#!/usr/bin/env python3
"""Price the saved 85 separator row on actual integral eligible-plus fields."""
from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import json
from time import monotonic

import p05_full32_cartan_85_correction_screen as S
C,W,L,M,E,ct,cl,B=S.C,S.W,S.L,S.C.M,S.E,S.ct,S.cl,S.B
put,accum=S.put,S.accum
P=S.P
BASE='p05_full32_cartan_85_correction_screen-20261204.json'

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    assert not a.out.exists()
    ts=monotonic()
    base=(P/BASE).read_bytes()
    jj=json.loads(base)
    z={(r,u,C.mask_word(m)):F(c) for (r,u,m),c in jj['exact_one_read_correction']['source_evaluated_coefficients']}
    assert z and not L.spec(3,z)
    meter=S.Meter()
    doc=dict(schema='p05-cartan-85-one-row-genuine-plus-correction-v1',
        relaxed_read_receipt=sha256(base).hexdigest(),
        relaxed_matching_column_is_genuine_ideal=True,
        relaxed_column_is_not_asserted_in_eligible_plus=True,
        no_target_reprobe=True,real_membership_not_decided=True)
    try:
        a0,a1,e=S.ops(meter)
        assert C.M.hash_obj([C.M.packed(a0),C.M.packed(a1)])==jj['correction_evaluator_sha']
        z0={k:v for k,v in a0.items() if k[0]==0}
        z1={k:v for k,v in a1.items() if k[0]==2}
        meter.stage='count-five bidegree-zero genuine ideal field basis'
        bank,pf=S.compact_values(5,0,meter)
        bb=[{(r,u,C.mask_word(m)):c for (r,u,m),c in v.items()} for v in bank]
        restricted=[L.spec(3,b) for b in bb]
        nr,ker=cl.exact_kernel(B.matrix(restricted),len(bb))
        assert (nr,len(ker))==(5,11)
        I=[L.lin(v,bb) for v in ker]
        assert all(not L.spec(3,y) for y in I)
        doc.update(source_profile=pf,genuine_ideal_count_five_bidegree_zero_dim=len(I),
                   matching_Cartan_rank=nr,source_leading_row_terms=len(z0),section_row_terms=len(z1))
        f=M.Coefficients()
        # On the r_lambda=0 coefficient block i_k is identically zero.
        # Compute just the evaluation read for h(z) at OLD and r_lambda=2.
        pt=dict(ct.OLD_POINT)
        hrow={}
        for ab in f.pairs:
            for j in range(32):
                k=(*ab,j)
                if any(i<16 for i in next(iter(f.columns[k]))):
                    continue
                x=f.project({k:F(1)})
                assert not f.contract(x,1)
                h=C.section(f,x)
                y=f.polynomial(h)
                assert all(sum(i<16 for i in v)==2 for v in y)
                v=sum(c*pt.get(a,0)*pt.get(b,0)*pt.get(d,0) for (a,b,d),c in y.items())
                if v:
                    hrow[k]=v
        cw,nodes,orb=W.orbit(f)
        hlevels={}
        for k,v in hrow.items():
            r,ww=cw[k]
            assert r==0
            hlevels.setdefault(ww,{})[k]=v
        hv={k:orb.read(v) for k,v in hlevels.items()}
        vals=[]
        meter.stage='right-inverse correction applied to one bounded evaluation row'
        for z in I:
            R=C.Read(nodes,S.CAP,z,cw,orb,({},{}))
            lead=sum(c*z.get((r,u,C.mask_word(m)),0) for (r,u,m),c in z0.items())
            val=F(0)
            for (r,u,m),c in z1.items():
                mm=C.mask_word(m)
                ww=tuple(a-b for a,b in zip(cl.sum_weight(mm),L.weights[u]))
                for j,d in hv.get(ww,{}).items():
                    val+=c*d*R.inner(j,u,mm,0)
            meter.inc(R.work)
            val=lead-val
            vals.append((str(lead),str(val-lead),str(val)))
            if val:
                coeff=F(jj['exact_one_read_correction']['target'])/val
                doc.update(row_not_separator_even_on_genuine_F=True,
                           witness_source_column=len(vals)-1,
                           witness_source_value=C.M.packed(z),unscaled_read=str(val),
                           correcting_coefficient=str(coeff))
                break
        doc.update(reads=vals)
    except (S.Bound,C.Stop) as e:
        doc['blocker']=e.args[0]
    doc.update(work=meter.work,elapsed=monotonic()-ts)
    a.out.write_text(json.dumps(doc,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':
    main()
