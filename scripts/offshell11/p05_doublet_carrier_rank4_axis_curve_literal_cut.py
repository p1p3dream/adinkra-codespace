"""Direct low-bidegree cut for own lifts on the identified H/R curve."""
from argparse import ArgumentParser
from hashlib import sha256
import json

from p05_doublet_carrier_rank4_axis_curve_support import (
    RAW_H, ROOT, emit_curve, run_singular, short_circuit,
)
from p05_doublet_carrier_rank4_projection_axis_sharpness import X_LEFT, Y_H

SOURCE = ("p05_doublet_carrier_rank4_axis_curve_support-20261202.json",
          "141847bc81b11d265e82862bdcf720937de55e068e8a02c0438b44834d867816")
CUT = r'''
matrix pinned[4][4];int jj,k;
for(k=5;k<=12;k++){
 for(ii0=1;ii0<=3;ii0++){for(jj=1;jj<=4;jj++){pinned[ii0,jj]=Z[ii0,jj];}}
 for(jj=1;jj<=4;jj++){pinned[4,jj]=Z[k,jj];}
 print(number(det(pinned)));
}
quit;
'''
ONE_CUT = r'''
matrix pinned[4][4];int jj;
for(ii0=1;ii0<=3;ii0++){for(jj=1;jj<=4;jj++){pinned[ii0,jj]=Z[ii0,jj];}}
for(jj=1;jj<=4;jj++){pinned[4,jj]=Z[5,jj];}
poly Dpin=dc(pinned);
ideal finite_enclosure=curve,Dpin;
'''


def exact_residue():
    code=short_circuit(True).replace(
        "ring r=13,(y1,y2,y3,y0,x0,x1,x2,x3),(dp(2),dp(2),dp(4));",
        "ring r=13,(dummy),dp;")
    names=("x0","x1","x2","x3","y0","y1","y2","y3")
    code=code.replace("ideal q0=std(ideal(0));","ideal q0=std(ideal(0));"+ "".join(
        f"poly {j}={v};" for j,v in zip(names,X_LEFT+Y_H)))
    return [int(v)%13 for v in run_singular(code+RAW_H+CUT)]


def main():
    p=ArgumentParser()
    p.add_argument("--emit-cut",action="store_true")
    args=p.parse_args()
    name,dig=SOURCE
    raw=(ROOT/"docs/11d-offshell-work/P05"/name).read_bytes()
    assert sha256(raw).hexdigest()==dig
    if args.emit_cut:
        print(emit_curve()+ONE_CUT,end="")
        return
    data=json.loads(raw)
    dx,dy=[data[f"{k}_projection_degree_upper_bound"] for k in ("left","right")]
    res=exact_residue()
    assert res==[11,8,12,4,4,9,10,4]
    assert data["raw_scale_cofactor_value"]==10
    d0,d1=data["envelope_bidegrees"][2]
    # Rows 5..8 each have one left-normal factor, unlike the four H rows.
    degree=(d0+1,d1)
    size=degree[0]*dx+degree[1]*dy
    print(json.dumps(dict(
        curve_enclosure_sha256=dig,
        split_prime=13,left_residue=X_LEFT,right_residue=Y_H,
        selected_augmented_rows=[1,2,3,5],
        all_first_three_H_and_literal_pin_minors_mod_13=res,
        scale_pivot_unit_mod_13=data["raw_scale_cofactor_value"],
        direct_cut_bidegree=degree,
        component_support_length_upper_bound=size,
        separate_left_axis_boundary_previous_upper_bound=data["left_boundary_support_length_upper_bound"],
        finite_ideal_on_identified_component="(I(C), Dpin); full pins can only shrink the support",
        scope="Own right point on the identified lifted H/R curve. Other right roots over the same left point are not tested; raw affine enclosure can also retain other components.",
    ),indent=2))


if __name__=="__main__":
    main()
