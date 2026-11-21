#!/usr/bin/env python3
"""Stage the polynomial extension gate at a complementary null pair."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import struct

from count_frozen_Maxwell_top_packet import plus
from count_frozen_physical_anchor_packets import minus
from seal_frozen_universal_pair_kernels import solve
from stage_frozen_Maxwell_top_intertwiners import columns
from stage_frozen_universal_orthogonal_pair import GAMMA_PIN, PIN, operators
from stage_frozen_universal_pair_einstein import half_masks, rarita_fibre, root_column, weyl_fibre


def accumulate(col, op):
    z=defaultdict(int)
    for (m,h,b),u in col.items():
        for k,v in root_column(m,h,b,*op):
            z[k]+=v*u
    return {k:v for k,v in z.items() if v}


def run(fixture,packet,sector,degree,grades,out,carrier=True):
    assert sector in ("Einstein","Rarita") and degree in (2,3,4)
    sw,vw,hw,gram,roots=operators(fixture,"opposite")
    bw,co,layout=(weyl_fibre(vw,gram,roots) if sector=="Einstein" else rarita_fibre(fixture,sw,vw,roots))
    if not carrier:
        hw=((0,)*5,)
    ops=[(columns(S),columns(H) if carrier else ({},),B) for (_,S,_,H),B in zip(roots,co,strict=True)]
    assert all(not col for col in ops[-1][-1]), "a null translation acts nontrivially on the coefficient fibre"
    masks=half_masks(sw)
    out.mkdir(parents=True,exist_ok=False)
    d=4 if sector=="Einstein" else 3
    results={}
    for band in packet["H" if carrier else "scale"]["matter"]["bands"]:
        r,ell=band["PBW_degree"],band["coefficient_degree"]
        if r not in grades:
            continue
        expected=band["covariant_inputs"]
        w=(2*ell+d-2*degree,0,0,0,0)
        assert w[0]==(29 if carrier else 30)-r
        addresses=sorted((m,a,b) for a,h in enumerate(hw) for b,g in enumerate(bw) for m in masks(r,minus(w,plus(h,g))))
        N=[]; root_rows={}; columns_m=[]
        for k in addresses:
            power={k:1}
            for j in range(degree+1):
                if not power:
                    break
                power=accumulate(power,ops[-1])
            N.append(bool(power))
            one={}
            for i,op in enumerate(ops[:-1]):
                for q,v in accumulate({k:1},op).items():
                    idx=root_rows.setdefault((i,*q),len(root_rows));one[idx]=v
            for q,v in power.items():
                idx=root_rows.setdefault((4,*q),len(root_rows));one[idx]=v
            columns_m.append(one)
        rows=[{} for _ in root_rows]
        buf=bytearray()
        for j,col in enumerate(columns_m):
            for i,x in sorted(col.items()):
                assert abs(x)<2**31
                rows[i][j]=x
                buf.extend(struct.pack("<IIi",i,j,x))
        fs={str(p):solve(rows,len(addresses),p) for p in (257,509)}
        assert all(x["nullity"]==expected for x in fs.values()), (r,expected,{p:z["nullity"] for p,z in fs.items()})
        prefix=out/f"g{r}"
        prefix.with_suffix(".coo").write_bytes(buf)
        table={"word_frame_fibre_addresses":addresses,"fibre_slots":layout,
               "rows":sorted(root_rows,key=root_rows.get)}
        prefix.with_suffix(".labels.json").write_text(json.dumps(table,separators=(",",":"))+"\n")
        results[str(r)]={"weight_doubled":w,"coefficient_degree":ell,"columns":len(addresses),"rows":len(rows),
                         "normal_power":degree+1,"nonzero_coordinate_images_under_normal_power":sum(N),
                         "mandatory_covariant_dimension":expected,"rank_results":fs,
                         "signed_payload_sha256":sha256(buf).hexdigest()}
        print(sector,degree,r,len(addresses),len(rows),expected,sum(N),flush=True)
    assert set(map(int,results))==set(grades)
    return {"schema":"11d-frozen-opposite-null-pair-polynomial-extension-stage-v1","sector":sector,
            "multiplier_degree":degree,"carrier":"frame" if carrier else "scale","bands":results,
            "root_order":[z[0] for z in roots],"literal_frozen_curvature_applied":False,
            "independent_frozen_K_claim":False}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("clifford","covariants","out"):
        p.add_argument(k,type=Path)
    p.add_argument("--sector",choices=("Einstein","Rarita"),required=True)
    p.add_argument("--exponent",type=int,required=True)
    p.add_argument("--grades",type=int,nargs="+",required=True)
    p.add_argument("--scale",action="store_true")
    a=p.parse_args()
    f=a.clifford.read_bytes(); c=a.covariants.read_bytes()
    assert sha256(f).hexdigest()==GAMMA_PIN and sha256(c).hexdigest()==PIN
    data=next(z["packets"] for z in json.loads(c)["cases"]
              if (z["sector"],z["multiplier_momentum_degree"])==(a.sector,a.exponent))
    z=run(json.loads(f),data,a.sector,a.exponent,a.grades,a.out,not a.scale)
    (a.out/"manifest.json").write_text(json.dumps(z,indent=2,sort_keys=True)+"\n")
