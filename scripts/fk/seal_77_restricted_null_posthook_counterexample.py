#!/usr/bin/env python3
"""Use an exact radical-volume input to disprove the strict X5 bridge on the 77-image."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import numpy as np


def digest(p):
    h=sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda:f.read(1<<20),b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    p=ArgumentParser(description=__doc__)
    for k in ("raw_dir","source_seal","metric","fourform","x5","out"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    w, m, g=map(lambda x:json.loads(x.read_bytes()),(a.source_seal,a.metric,a.fourform))
    assert w["ordinary_highest_Weyl_zero_in_characteristic_zero"]
    assert m["ordinary_Riemann_zero_on_null"] and not m["independent_scale_needed_on_null"]
    assert g["proved_zero_on_reference_null_G4_highest_row"]
    assert g["normalized_null_momentum_B5"]==[1]+[0]*10
    q=[json.loads(x) for x in a.x5.read_text().splitlines()]
    assert [x["prime"] for x in q]==[1073741783,1073741723,1073741719]
    key,val,imag=q[0]["witness"]
    assert val==176 and imag==0
    assert all(x["errors"]==0 and x["nodes"]==1 and x["routes"]==1 and x["source_p0_squared_terms"]==90090
               and x["raw_L1"]==91909280 and x["witness"]==[key,val,imag] for x in q)
    mask=key&0xffffffff
    free_spinor=key>>32
    assert free_spinor==0 and mask==0x803f7c01
    active_mask=0xffff
    radical_mask=0xffff0000
    required_radical=(mask&radical_mask).bit_count()
    assert required_radical==7
    input_mask=radical_mask&~mask
    assert input_mask.bit_count()==9
    output_mask=mask|input_mask
    assert output_mask==0xffff7c01
    min_r=(16+4-1-3+1)//2
    assert min_r==8 and min_r+input_mask.bit_count()>16
    # Direct replay of this one coefficient. D0 appends exterior 0
    # with sign +, and a contraction cannot reach exterior degree 13.
    precursor=mask^1
    dt=np.dtype([("a","u1"),("b","u1"),("spin","u1"),("mask","<u4"),
                 ("lo","<u8"),("hi","<u8")],align=False)
    assert dt.itemsize==23
    raw=[]; observed=0
    for r in w["verified_sources"]:
        f=a.raw_dir/f"exact-source-column-{r['column']:02}.bin"
        assert digest(f)==r["raw_sha256"] and f.stat().st_size==23*r["terms"]
        v=np.memmap(f,mode="r",dtype=dt)
        matches=v[(v["a"]==0)&(v["b"]==0)&(v["spin"]==free_spinor)&(v["mask"]==precursor)]
        x=sum((int(t["lo"])+(int(t["hi"])<<64))-((1<<128) if int(t["hi"])>>63 else 0)
              for t in matches)
        weighted=x*r["coefficient"]
        raw.append({"column":r["column"],"raw_matches":len(matches),"unweighted":x,"weighted":weighted})
        observed+=weighted
    assert observed==val
    inversions=sum((mask>>i).bit_count() for i in range(16,32) if input_mask>>i&1)
    assert inversions==9
    final=observed*((-1)**inversions)
    out={
        "schema":"11d-77-image-literal-strict-curvature-vs-X5-null-counterexample-v1",
        "source_line":"8 A1 - 4 A2 - A15 + A16 + A17 - A18",
        "momentum_pure_B5_p0":True,"independent_scale":0,
        "source_jet_nonzero_spinor_slot":free_spinor,
        "source_jet_radical_mask":f"{input_mask:#010x}","source_jet_radical_degree":input_mask.bit_count(),
        "x5_pbw_mask_before_right_multiply":f"{mask:#010x}",
        "x5_pbw_mask_after_right_multiply":f"{output_mask:#010x}",
        "x5_exact_nonzero_coefficient_after_right_multiply":final,
        "x5_raw_coefficient_replay":raw,
        "strict_psi_minimum_radical_degree":min_r,
        "why_strict_psi_vanishes":"The composed operator has momentum/derivative weight 20. The free input slot has first doubled weight at least -1, and the vector-spinor target at most +3. On pure p0 a PBW band therefore needs at least (20-1-3)/2=8 radical factors. Right multiplication by the 9-factor radical volume annihilates every such term.",
        "ordinary_Riemann":0,"strict_G4":0,"strict_Rarita_curl":0,
        "source_jet_carrier":"regular fixed-null PBW algebra, with exterior radical basis and full active Clifford factor",
        "scope":"Ordinary strict curvatures do not determine X5 on the actual evaluated 77-column image, even after mass-shell base change. A global polynomial factor would specialize to this fibre and is impossible. No claim about a factor with a mass-shell pole, scalar-preserving gauge variations alone, or altered physical extractions.",
        "input_sha256":{x.name:digest(x) for x in (a.source_seal,a.metric,a.fourform,a.x5)},
    }
    with a.out.open("x") as f:
        json.dump(out,f,indent=2,sort_keys=True)
        f.write("\n")


if __name__=="__main__":
    main()
