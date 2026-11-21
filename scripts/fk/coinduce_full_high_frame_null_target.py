#!/usr/bin/env python3
"""Independently coinduce all null-line target PBW layers from the actual head."""
import argparse
from collections import Counter
from fractions import Fraction as Q
import gzip
from itertools import combinations,combinations_with_replacement
import json
from pathlib import Path

from compile_high_frame_first_momentum_head import enc
from reconstruct_high_frame_source_head import Columns,gxor
from replay_explicit_high_frame_first_order import dec
from solve_descendant_reduced_null_module import FIBRES,derivative,dot,mul,psi_embedding,terms
from stage_frozen_frame28_top_rarita import ALL,digest
from stage_h26_coupled_symbol_probe import bitmask,normalized_inputs,offsets
from stage_high_frame_second_order_A3_target import form_quotient
from stage_high_frame_second_order_uncurled_target import hbar,known_order_one,vbar
from verify_descendant_reduced_null_physical import build_metric_rows


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("directory",type=Path)
    a=p.parse_args()
    root,d=a.root,a.directory
    n=root/"physical-fk-unchanged-descendant-prolongation-20261119"
    b=d/"boost-projected"
    f=d/"second-order"
    out=d/"third-order"
    out.mkdir(exist_ok=True)
    paths=dict(null=n/"prolongation-null-fixture.json",maps=n/"null-rational-maps-and-minors.json",
               seed=n/"reduced-null-minimal-module.json",
               normalized=n/"reduced-null-physical-module-verification-v2.json",
               projected_head=b/"intrinsic-head-and-Ward-residuals.json.gz",
               first_uncurled=b/"uncurled-correction-targets.json",
               first_form=f/"required-H26-A29.json",second_uncurled=f/"required-uncurled-t2-potentials.json",
               second_form=f/"third-order-required-total-A27.json")
    payload={k:json.loads(gzip.decompress(v.read_bytes()) if v.suffix==".gz" else v.read_bytes())
             for k,v in paths.items()}
    digest_in={k:digest(v) for k,v in paths.items()}
    old=payload["projected_head"]
    cl,_,_,_,sh,cs,_=normalized_inputs(root)
    data,fix,seed,norm=(payload[k] for k in ("null","maps","seed","normalized"))
    assert norm["physical_ranks_h_A_psi_and_joint_boson"]==[44,84,128,128]
    assert seed["input_sha256"]=={paths[k].name:digest_in[k] for k in ("null","maps")}|{
        "null-clifford-section-complete-fixture.json":digest(root/"physical-fk-pure-primitive-source-20261119/null-clifford-section-complete-fixture.json")}
    _,form_masks,amat,_=terms(data,cl,fix)
    _,vt=psi_embedding(data,fix)
    spin=[{} for _ in range(FIBRES)]
    for m,k,ar,ad,ir,id0 in seed["exact_solutions"][0]["psi_seeds"]:
        spin[m][k]=(Q(ar,ad),Q(ir,id0))
    vv=[{(i//32+1,i%32):z for i,row in enumerate(vt) if any(z:=dot(row,v))} for v in spin]
    pairs=list(combinations_with_replacement(range(2,11),2))
    hmat=build_metric_rows(cl,vt,pairs)
    hh=[{ij:z for ij,row in zip(pairs,hmat[0]) if any(z:=dot(row,spin[m^1]))}
        for m in range(FIBRES)]
    aa=[{(f,):z for f,row in zip(form_masks,amat[0]) if any(z:=dot(row,spin[m^1]))}
        for m in range(FIBRES)]
    assert all(not f0&3 for x in aa for (f0,) in x)
    assert all(sum(x.get((i,i),(0,0))[j] for i in range(2,11))==0 for x in hh for j in (0,1))
    solver=Columns()
    for m,u in enumerate(vv):
        if not u:
            continue
        assert m.bit_count()&1
        for phase in (0,1):
            z={}
            for field,x in u.items():
                y=mul((0,1) if phase else (1,0),x)
                for j,t in enumerate(y):
                    if t:
                        z[field+(j,)]=t
            assert solver.add(z,{(m,phase):1})
    assert len(solver.piv)==256
    first=known_order_one(old,payload["first_uncurled"],payload["first_form"])
    head={}
    for phase in (0,1):
        k=("real","imag")[phase]
        for (o,w,i,s),v in vbar(dec(old["v_"+k])).items():
            if o==0:
                assert w==ALL
                head[i,s,phase]=v
    terms0=solver.solve(head)
    assert terms0
    top={}
    for m in range(FIBRES):
        z=(terms0.get((m,0),0),terms0.get((m,1),0))
        if any(z):
            top[m]=z
    expected_order_0={phase:(
        {x:v for x,v in hbar(dec(old["h_"+phase])).items() if x[0]==0},
        {x:v for x,v in form_quotient(dec(old["A_"+phase])).items() if x[0]==0},
        {x:v for x,v in vbar(dec(old["v_"+phase])).items() if x[0]==0}) for phase in ("real","imag")}
    expected_order_2={k:(dec(payload["second_uncurled"]["targets"][k]["h27"]),
                         dec(payload["second_form"]["target"][k]["A27"]),
                         dec(payload["second_uncurled"]["targets"][k]["v28"]))
                      for k in ("real","imag")}
    all_counts=[]
    for order in range(9):
        hh_order={}
        aa_order={}
        vv_order={}
        for length in (2*order,2*order+1):
            for holes in combinations(range(16),length):
                mask=ALL^bitmask(holes)
                phase=(-1)**(mask.bit_count()*(mask.bit_count()-1)//2+
                            sum((mask&((1<<d)-1)).bit_count() for d in holes))
                for m,c in top.items():
                    exp=0
                    for j in holes:
                        exp+=int(m.bit_count()%2==0)
                        m,z=derivative(j,m)
                        c=mul(c,z)
                    assert exp==order
                    for table,dst in ((vv,vv_order),) if not length&1 else ((hh,hh_order),(aa,aa_order)):
                        for k,x in table[m].items():
                            for pm,v in enumerate(mul(c,x)):
                                addr=(pm,order,mask,*k)
                                v0=dst.get(addr,0)+phase*v
                                if v0:
                                    dst[addr]=v0
                                else:
                                    dst.pop(addr,None)
        for j,dst in enumerate((hh_order,aa_order,vv_order)):
            for pm,o,w,*opt in dst:
                assert not pm and o==order
                ss=offsets(i for i in range(16) if not (w>>i)&1)
                tag=(ss^sh[opt[0]]^sh[opt[1]] if j==0 else
                     ss^gxor(opt[0],sh) if j==1 else ss^sh[opt[0]]^opt[1])
                assert tag==(16 if j==2 else 16^cs),(order,j,tag)
            for pm,name in enumerate(("real","imag")):
                values={k[1:]:v for k,v in dst.items() if k[0]==pm}
                if order==0:
                    assert values==expected_order_0[name][j]
                elif order==1:
                    assert values==first[name][j]
                elif order==2:
                    assert values==expected_order_2[name][j]
        counts=[len(x) for x in (hh_order,aa_order,vv_order)]
        all_counts.append(counts)
        record={"order":order,"h":enc({k[1:]:v for k,v in hh_order.items()}),
                "A":enc({k[1:]:v for k,v in aa_order.items()}),"v":enc({k[1:]:v for k,v in vv_order.items()})}
        file=out/f"coinduced-target-order-{order}.json.gz"
        file.write_bytes(gzip.compress(json.dumps(record,sort_keys=True,separators=(",",":")).encode(),mtime=0))
        print(order,counts,flush=True)
    r=dict(schema="11d-complete-null-line-target-from-actual-fock-head-v1",input_sha256=digest_in,
           reconstructed_actual_top_seed=enc(terms0),layer_counts_h_A_v=all_counts,
           same_actual_order_zero_one_two_quotients=True,
           gaussian_Phases_normalized_and_entirely_real=True,
           layer_sha256={k:digest(out/f"coinduced-target-order-{k}.json.gz") for k in range(9)},
           scope=("Finite PBW coinduction after Rees-rescaling the independently verified 256-state "
                  "physical Clifford module. Not a literal frame source certificate."))
    (out/"full-target-coinduction-sealed.json").write_text(json.dumps(r,sort_keys=True,indent=2)+"\n")


if __name__=="__main__":
    main()
