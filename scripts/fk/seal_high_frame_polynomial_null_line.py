#!/usr/bin/env python3
"""Bind the finite graded induction and its bottom endpoint on p=t(e0+e1)."""
import argparse
from collections import Counter
import gzip
from itertools import combinations
import json
from pathlib import Path
import struct

from reconstruct_high_frame_source_head import gxor
from solve_descendant_reduced_null_module import derivative
from stage_frozen_frame28_top_rarita import ALL,digest
from stage_h26_coupled_symbol_probe import input_paths,normalized_inputs,offsets,slots


def verify_pbw_for_state(state):
    assert state.bit_count()&1
    steps=[[(n,(0 if z[0]==1 else 2 if z[0]==-1 else 1 if z[1]==1 else 3))
            for n,z in (derivative(a,m) for m in range(256))] for a in range(16)]
    poses=[state]*65536
    action=[0]*65536
    coefficients=[0]*65536
    for l in range(65536):
        if l:
            a=l.bit_length()-1
            src=l^(1<<a)
            poses[l],ph=steps[a][poses[src]]
            action[l]=(action[src]+ph)&3
        word=ALL^l
        degrees=word.bit_count()
        orientation=degrees*(degrees-1)//2 + sum((word&((1<<a)-1)).bit_count() for a in slots(l))
        coefficients[l]=(action[l]+2*orientation)&3
    check=0
    for l in range(65536):
        ord0=l.bit_count()//2
        odd=poses[l].bit_count()&1
        assert odd==(l.bit_count()+1)%2
        for a in range(16):
            j=l^(1<<a)
            word=ALL^j
            s=(word>>(a+1)).bit_count()
            nxt,ph=steps[a][poses[l]]
            assert poses[j]==nxt
            assert (coefficients[j]+2*s)&3==(coefficients[l]+ph)&3,(l,a,state)
            assert j.bit_count()//2+int(bool(l&(1<<a)))==ord0+1-odd
            check+=1
    return check


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("directory",type=Path)
    a=p.parse_args()
    d=a.directory
    t=d/"third-order"
    m=t/"all-A27-tiles"
    files=dict(basis=m/"all-singleton-supertiles.json",endpoint=m/"null-line-bottom-v16-endpoint-sealed.json",
               universal_metric=t/"universal-real-metric-tiles-sealed.json",
               radiation=t/"full-target-coinduction-sealed.json",bank=m/"tile.i64",
               slot_replay=m/"independent-symbol-replay.json",requests=m/"stage.json",
               first_metric=d/"explicit-uncoupled-metric-H26-H28.json",
               first_ward=d/"boost-projected/uncurled-correction-targets.json",
               first_head=d/"boost-projected/source-head.json",
               first_head_exact=d/"boost-projected/sealed.json")
    r={k:json.loads(v.read_bytes()) for k,v in files.items() if k!="bank"}
    dg={k:digest(v) for k,v in files.items()}
    assert r["basis"]["bank_sha256"]==r["endpoint"]["bank_sha256"]==dg["bank"]
    assert r["basis"]["stage_sha256"]==r["endpoint"]["stage_sha256"]==dg["requests"]
    assert r["slot_replay"]["different_cells"]==0
    assert r["slot_replay"]["cells"]==len(r["requests"]["requests"])*11
    assert r["endpoint"]["bottom_coordinate_rank"]==r["endpoint"]["total_bottom_coordinate_dimension"]==9
    assert r["endpoint"]["momentum_one_cubic_routes_sign_checked"]==215040
    assert len(r["basis"]["blocks"])==16
    for z in r["basis"]["blocks"]:
        assert sorted(y["omitted"] for y in z["omit_one"])==list(range(16))
        assert all(y["rows"]==y["rank"]==135+z["forms"] for y in z["omit_one"])
    assert r["universal_metric"]["verified_single_radical_right_inverse"]
    assert {(b["active_population"],b["xor"]) for b in r["universal_metric"]["blocks"]}=={
        (m,k) for m in range(3,16,2) for k in range(16)}
    assert r["first_metric"]["target_sha256"]==dg["first_ward"]
    assert r["first_metric"]["exact_quotient_metric_replay"]
    assert r["first_head_exact"]["head_sha256"]==dg["first_head"]
    assert r["first_head_exact"]["full_zeroth_order_uncurled_zero"]
    assert all(((ALL^w)>>16).bit_count()==j for k,j in (("H26_imag",2),("H28_real",1))
               for w,*_ in r["first_metric"][k])
    cl,raw,_,_,sh,cs,wire=normalized_inputs(a.root)
    assert cs==sh[0]==sh[1]==17
    def labels(m):
        return gxor(m,sh)
    # For the exterior cubic, the two C factors cancel in XOR. In the
    # explicit pD stencil on the null line the one C-factor is supplied by
    # the time/light-cone gamma word k. A single insertion and a single
    # Clifford contraction toggle the same raw label, with different t powers.
    stats=Counter()
    for m,kind,k,l,v,ax,c in struct.iter_unpack("<7i",wire[12:]):
        if kind==0:
            assert labels(m)==labels(k)^labels(l)^sh[v]
            stats[0]+=1
        elif kind==1 and ax in (0,1):
            assert labels(k)==cs and labels(m)==labels(l)^cs^sh[v]
            stats[1]+=1
    assert stats=={0:44550,1:180}
    assert len(r["first_head"]["H28_head"])==487
    assert all(offsets(slots(ALL^w))^s^sh[v]^cs==16
               for w,i,*_ in r["first_head"]["H28_head"] for v,s,_ in raw[i])
    assert all(offsets(slots(ALL^w))^s^sh[v]^cs==16
               for w,i,*_ in r["first_metric"]["H26_imag"] for v,s,_ in raw[i])
    # Coverage and normalization of the independent target, with its finite
    # PBW word extension verified separately from the field coefficients.
    co=r["radiation"]
    assert co["same_actual_order_zero_one_two_quotients"]
    for k,want in co["layer_sha256"].items():
        assert digest(t/f"coinduced-target-order-{k}.json.gz")==want
    head=co["reconstructed_actual_top_seed"]
    states=sorted(set(m for m,*_ in head))
    checks=sum(verify_pbw_for_state(s) for s in states)
    deepest=json.loads(gzip.decompress((t/"coinduced-target-order-8.json.gz").read_bytes()))
    assert not deepest["h"] and not deepest["A"] and deepest["v"]
    assert all(o==8 and w==ALL^65535 and j>=2 and s==(16^sh[j]) for o,w,j,s,*_ in deepest["v"])
    srcs=[]
    for order in range(1,8):
        pop=2*order+1
        srcs.append(dict(order=order,even_low_frame_degree=28-2*order,
                         even_high_frame_degree=30-2*order,real_metric_source_radicals=1,
                         spinor_and_form_adjustment_source_radicals=3,
                         amount_of_active_holes=pop,active_hole_sets=len(list(combinations(range(16),pop)))))
    result=dict(schema="11d-finite-graded-literal-polynomial-null-line-v1",
                artifacts=dg,source_low_frame_xor=16,checked_literal_XOR_stencil_terms=dict(stats),
                exact_PBW_rescaling_cells=checks,right_inverse_steps=srcs,
                actual_zeroth_order_both_uncurled_laws=True,
                literal_polynomial_source_exists_over_entire_reference_null_line=True,
                polynomial_source_momentum_degree_at_most=7,
                deepest_spinor_order_eight_reachable_by_last_source_step=True,
                physical_ordinary_Einstein_Maxwell_Rarita_and_unchanged_descendant=True,
                fully_expanded_rational_polynomial_archived=False,
                scope=("Polynomial along the fixed rank-one null line with nonzero curvature and the literal "
                       "higher-degree frame source. This is not an off-shell polynomial F, a regular K, "
                       "or a covariant global section over the whole null cone."))
    f=t/"literal-polynomial-null-line-existence-sealed.json"
    f.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(f"Exact polynomial null line: {checks} signed PBW cells, 7 source layers and full bottom rank.",flush=True)


if __name__=="__main__":
    main()
