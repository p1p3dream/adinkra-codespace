#!/usr/bin/env python3
"""Choose literal coordinates separating the entire divided four-form envelope."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from count_frozen_Maxwell_top_packet import plus
from count_frozen_physical_anchor_packets import minus
from seal_frozen_universal_pair_kernels import solve
from stage_frozen_Maxwell_top_intertwiners import columns
from stage_frozen_universal_orthogonal_pair import GAMMA_PIN, operators


def mover(m,op):
    z=m
    while z:
        b=z&-z;z^=b
        for k,n in op[b.bit_length()-1].items():
            t=1<<k
            if not (m&t):
                sign=(-1)**(m&(max(b,t)-min(b,t))&~min(b,t)).bit_count()
                yield m^b^t,n*sign


def stage(fixture,envelope):
    sw,vw,_,_,roots=operators(fixture,"opposite")
    trans=[i for i,w in enumerate(vw) if not w[0]]
    assert len(trans)==9
    minus_spin=[i for i,w in enumerate(sw) if w[0]==-1]
    plus_spin=[i for i,w in enumerate(sw) if w[0]==1]
    assert len(minus_spin)==len(plus_spin)==16
    plus_volume=sum(1<<i for i in plus_spin)
    ops=[]
    for delta,S,L,_ in roots[:-1]:
        A=S[np.ix_(minus_spin,minus_spin)]
        B=L[np.ix_(trans,trans)]
        assert not np.any(S[np.ix_(plus_spin,minus_spin)])
        ops.append((delta,columns(A),columns(B)))
    masks={}
    for k in range(17):
        by=defaultdict(list)
        for t in combinations(range(16),k):
            m=sum(1<<j for j in t)
            w=tuple(sum(sw[minus_spin[j]][i] for j in t) for i in range(1,5))
            by[w].append(m)
        masks[k]=by
    forms=[(sum(1<<i for i in t),tuple(sum(vw[trans[j]][i] for j in t) for i in range(1,5)))
           for t in combinations(range(9),3)]
    out={}
    for sector,inventory in envelope["sections"].items():
        mu=inventory["coefficient_highest_weight_doubled"]
        bands={}
        for b in inventory["bands"]:
            expected=b["fourform"]
            if not expected:
                continue
            r=b["PBW_degree"]
            inputs=sorted((x,f) for f,fw in forms for x in masks[r-16].get(minus(mu,fw),()))
            source_rows={};bank=[]
            for x,y in inputs:
                col=defaultdict(int)
                for idx,(delta,A,B) in enumerate(ops):
                    for c,z in mover(x,A):
                        col[source_rows.setdefault((idx,c,y),len(source_rows))]+=z
                    for c,z in mover(y,B):
                        col[source_rows.setdefault((idx,x,c),len(source_rows))]+=z
                bank.append(col)
            rows=[{} for _ in source_rows]
            for j,X in enumerate(bank):
                for i,v in X.items():
                    if v: rows[i][j]=v
            field={str(p):solve(rows,len(inputs),p) for p in (257,509)}
            assert all(x["nullity"]==expected for x in field.values())
            assert field["257"]["free_columns"]==field["509"]["free_columns"]
            literal=[]
            for j in field["257"]["free_columns"]:
                m,f=inputs[j]
                w=plus_volume+sum(1<<minus_spin[i] for i in range(16) if m&(1<<i))
                form=[trans[i] for i in range(9) if f&(1<<i)]
                assert w.bit_count()==r
                literal.append({"PBW_Weyl_mask":w,"fourform_Cartan_indices":[1,*form],
                                "oriented_first_leg_is_p":True})
            bands[str(r)]={"literal_rows_on_highest_fibre_contraction":literal,
                           "Cartan_highest_columns_before_roots":len(inputs),
                           "root_rows":len(rows),"verified_coordinate_rank":expected,
                           "field_ranks":{p:v["rank"] for p,v in field.items()}}
            print(sector,r,len(inputs),expected,flush=True)
        assert sum(v["verified_coordinate_rank"] for v in bands.values())==inventory["totals"]["fourform"]
        out[sector]={"contract_with_highest_dual_fibre_weight_doubled":mu,"bands":bands,
                     "separating_row_count":inventory["totals"]["fourform"]}
    return out


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("clifford","envelope","output"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    f=a.clifford.read_bytes(); t=a.envelope.read_bytes()
    assert sha256(f).hexdigest()==GAMMA_PIN
    z=stage(json.loads(f),json.loads(t))
    with a.output.open("x") as out:
        json.dump({"schema":"11d-frozen-divided-pair-fourform-separating-rows-v1",
                   "envelope_sha256":sha256(t).hexdigest(),"sectors":z,
                   "curvature_operator_on_all_source_inputs_run":False},out,indent=2,sort_keys=True)
        out.write("\n")
