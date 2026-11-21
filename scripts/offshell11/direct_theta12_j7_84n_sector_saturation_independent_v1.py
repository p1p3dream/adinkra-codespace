#!/usr/bin/env python3
"""Independent selected-coordinate rank and full W-covector support audit."""

from collections import defaultdict
from fractions import Fraction
import hashlib
import json
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as guided
import direct_theta11_j7_theta12_k8_swap_canary_independent_v1 as swap


ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"
PRIMARY=BASE/"theta12_j7_84n_sector_saturation_v1.json"
RANK=BASE/"theta12_j7_j5scalar_selected_rank_12p_v1.json"
TARGET=BASE/"theta11_target_highest_fast_j4_16.json"
PAIR=BASE/"theta11_pair_j4_16.json"
W=BASE/"theta9_w320_dual_pairing.json"
SOURCE=BASE/"theta10_j0123_lift_relation_basis.json"
COPIES=[BASE/f"theta12_j7_j5scalar_12p_correction_copy{s:02d}_{n:02d}_v1.json"
        for s,n in ((0,8),(8,8),(16,8),(24,8),(32,8),(40,7))]
SOURCES=[BASE/"theta12_j7_j5scalar_12p_source_copy00_02_v1.json"]
OUT=BASE/"theta12_j7_84n_sector_saturation_independent_v1.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def rank_mod(rows,p):
    work=[[x%p for x in row] for row in rows]
    m=len(work)
    n=len(work[0])
    pivots=[]
    r=0
    for c in range(n):
        q=next((i for i in range(r,m) if work[i][c]),None)
        if q is None:
            continue
        work[r],work[q]=work[q],work[r]
        inv=pow(work[r][c],-1,p)
        work[r]=[(x*inv)%p for x in work[r]]
        for i in range(r+1,m):
            factor=work[i][c]
            if factor:
                work[i]=[(a-factor*b)%p for a,b in zip(work[i],work[r])]
        pivots.append(c)
        r+=1
        if r==m:
            break
    return r,pivots


def rank_fraction(rows):
    work=[list(row) for row in rows]
    m=len(work)
    n=len(work[0])
    rank=0
    for col in range(n):
        pivot=next((i for i in range(rank,m) if work[i][col]),None)
        if pivot is None:
            continue
        work[rank],work[pivot]=work[pivot],work[rank]
        scale=work[rank][col]
        work[rank]=[x/scale for x in work[rank]]
        for i in range(rank+1,m):
            if work[i][col]:
                factor=work[i][col]
                work[i]=[x-factor*y for x,y in zip(work[i],work[rank])]
        rank+=1
        if rank==m:
            break
    return rank


def preaction():
    _,actions=batch.probe.actions()
    forms=guided.form_adapter("84","84n")
    covectors=json.loads(W.read_text())["highest_covectors"]
    results={}
    for typ in ("16","128"):
        for copy,covector in enumerate(covectors[typ]["covector_rows"]):
            values=defaultdict(lambda:[0,0])
            for flat,wr,wi in covector:
                a,alpha=divmod(flat,32)
                for beta in range(16,32):
                    for form,ar,ai in actions[a,alpha,beta]:
                        for ext,er,ei in forms.get(form,()):
                            real=wr*ar-wi*ai
                            imag=wr*ai+wi*ar
                            values[beta,ext][0]+=real*er-imag*ei
                            values[beta,ext][1]+=real*ei+imag*er
            results[typ,copy]={key:tuple(pair) for key,pair in values.items()
                               if any(pair)}
    return results


def main():
    assert not OUT.exists()
    paths=[PRIMARY,RANK,TARGET,PAIR,W,SOURCE,*COPIES,*SOURCES]
    data={p:json.loads(p.read_text()) for p in paths}
    assert all(x["passed"] for x in data.values())
    target=data[TARGET]
    pair=data[PAIR]
    assert target["weight_columns"]-target["rank"]==18
    assert len(target["free_columns"])==target["multiplicity"]==18
    assert target["exact_raising_residual"]["kernel_vectors"]==18
    assert target["exact_raising_residual"]["rows"]==target["raising_rows"]
    assert target["exact_raising_residual"]["single_entry_mutation_control"][
        "single_entry_plus_one_residual"]!=0
    assert pair["exterior_highest_copies"]==18
    # Exterior factor interchange is invertible, has parity (-1)^(4*7)=+1,
    # and commutes with each diagonal raising generator. The first seed is
    # independently checked as a signed physical pivot and action canary.
    swap_data=json.loads((BASE/"theta11_j7_theta12_k8_swap_canary_independent_v1.json").read_text())
    assert swap_data["passed"] and swap_data["target_swapped_degree"]==[7,4]
    assert swap_data["target_and_swapped_raising_residuals"]==[0,0,0,0]
    assert swap_data["target_factor_swap_sign"]==1
    responses=preaction()
    a,b=responses["16",0],responses["16",2]
    assert len(a)==len(b)==26 and a.keys()==b.keys()
    assert all(a[key]==tuple(-x for x in b[key]) for key in a)
    assert not responses["16",1] and not responses["16",3]
    assert not responses["128",0] and not responses["128",1]
    primary=data[PRIMARY]
    assert primary["preaction_nonzero_keys_per_w16_copy"]==[26,0,26,0]
    assert primary["preaction_nonzero_keys_per_w128_copy"]==[0,0]
    masks=data[RANK]["target_masks"]
    assert len(masks)==44 and len({row["physical_mask"] for row in masks})==44
    correction=[]
    for path in COPIES:
        x=data[path]
        assert x["target_masks"]==masks
        assert len(x["responses"])==x["count"]
        assert x["start"]==len(correction)
        for col in x["responses"]:
            assert len(col)==44
            assert all(z[0][1]==z[1][1]==1 and z[1][0]==0 for z in col)
            correction.append([z[0][0] for z in col])
    assert len(correction)==47
    matrix=[[correction[c][r] for c in range(47)] for r in range(44)]
    rank1,_=rank_mod(matrix,65521)
    rank2,_=rank_mod(matrix,65519)
    assert rank1==rank2==18
    source=[]
    for path in SOURCES:
        x=data[path]
        assert x["target_masks"]==masks
        for col in x["responses"]:
            assert len(col)==44 and all(z[1][0]==0 for z in col)
            source.append([Fraction(*z[0]) for z in col])
    assert len(source)==2
    joined=[[*(Fraction(correction[c][r]) for c in range(47)),
             *(source[c][r] for c in range(2))] for r in range(44)]
    def residue(x,p):
        return x.numerator*pow(x.denominator,-1,p)%p
    assert all(rank_mod([[residue(x,p) for x in row] for row in joined],p)[0]==18
               for p in (65521,65519,65537,1000003))
    assert rank_fraction(joined)==18
    # Rank 18 modulo a prime proves rank >=18 over Q. The complete exterior
    # highest multiplicity and W-covector support give the upper bound 18.
    # A one-cell mutation outside the rank-18 matrix should breach that bound.
    mutated=False
    for r in range(44):
        for c in range(47):
            old=matrix[r][c]
            matrix[r][c]=old+1
            if rank_mod(matrix,65521)[0]==19:
                mutated=(r,c)
                matrix[r][c]=old
                break
            matrix[r][c]=old
        if mutated:
            break
    assert mutated
    report={"schema":"direct-theta12-j7-84n-sector-saturation-independent-v1",
            "passed":True,"selected_masks":44,"correction_columns":47,
            "modular_ranks":{"65521":rank1,"65519":rank2},
            "exact_rank_from_modular_lower_and_character_upper":18,
            "j7_type16_exterior_highest_multiplicity":18,
            "preaction_supports":{"w16":[len(responses["16",i]) for i in range(4)],
                                  "w128":[len(responses["128",i]) for i in range(2)]},
            "w16_copy0_negative_copy2_on_all26_keys":True,
            "joined_two_displayed_sources_rank":18,
            "one_cell_mutation_to_rank19":{"row":mutated[0],"column":mutated[1]},
            "input_sha256":{str(path.relative_to(ROOT)):sha(path) for path in
                            paths+[BASE/"theta11_j7_theta12_k8_swap_canary_independent_v1.json"]},
            "scope":"Independent all-W-covector preaction support and 44-mask k7/84n correction rank. Rank18 modulo two primes plus the exact type16 highest multiplicity18 and W16 copy0-minus-copy2 support proves saturation of this one invariant target sector. Does not address other source branches, j6 compatibility, or a full first-lift verdict."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":
    main()
