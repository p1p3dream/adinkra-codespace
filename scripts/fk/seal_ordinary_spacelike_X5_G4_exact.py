#!/usr/bin/env python3
"""Prove the spacelike scale-completed G4 identity and isolate the sole possible line."""
from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from math import gcd,lcm,prod
from pathlib import Path
from struct import unpack
import numpy as np

from audit_p0_capture_and_weyl_scalar import DT
from replay_ordinary_null_weyl_dependencies import P,check_null_chart,sha


def obj(f):
    return json.loads(f.read_text())


def main():
    a=ArgumentParser(description=__doc__)
    for name in ("prior","rank_screen","plan","tables","source","source_seal","first_log","replays","out"):
        a.add_argument(name,type=Path)
    p=a.parse_args()
    prior=obj(p.prior); screen=obj(p.rank_screen); plan=obj(p.plan/"sealed-plan.json")
    assert prior["generic_ordinary_joint_rank_lower_bound_on_constant_family"]==76
    assert screen["inputs"]["rank_76_prior_sha256"]==sha(p.prior)
    assert screen["inputs"]["route_plan_sha256"]==sha(p.plan/"sealed-plan.json")
    route=p.plan/"full-space.txt"
    n=plan["full_chart_routes"]["space"]["routes"]
    assert n==2636 and plan["full_chart_routes"]["space"]["route_sha256"]==sha(route)
    assert plan["clifford_table_sha256"]==sha(p.tables)
    check_null_chart(p.tables)
    b=unpack("<24576I",p.tables.read_bytes()[12:12+4*24576])
    for d in range(32):
        row=[]
        for j in range(32):
            off=2048+22*(32*d+j)
            val=tuple((b[off+k]+b[off+2+k])%P[0] for k in (0,1))
            if any(val):row.append((j,val))
        partner=(d&16)+15-(d%16)
        assert len(row)==1 and row[0][0]==partner and row[0][1] in ((0,1),(0,P[0]-1))
    norm=0;raw_hashes={}
    s=obj(p.source_seal)
    assert prior["original_X5_Weyl_receipt_sha256"]==sha(p.source_seal)
    for r in s["verified_sources"]:
        f=p.source/f"exact-source-column-{r['column']:02}.bin"
        assert sha(f)==r["raw_sha256"]
        z=np.memmap(f,dtype=DT,mode="r")
        assert len(z)==r["terms"]
        n1=0
        for i in range(0,len(z),1<<19):
            one=z[i:i+(1<<19)]
            x=one["lo"].view("<i8")
            assert np.all(one["hi"]==np.where(x<0,np.uint64(2**64-1),np.uint64(0)))
            assert int(x.min())>-(1<<63)
            q=np.abs(x)
            n1+=int(q.sum()) if int(q.max())*len(x)<1<<63 else sum(map(int,q))
        norm+=abs(r["coefficient"])*n1
        raw_hashes[r["column"]]=r["raw_sha256"]
    den=[];values=[]
    for line in route.read_text().splitlines():
        d,*x=map(int,line.split())
        roots=x[:d]
        m,u,uq,v,vq=x[d:]
        den.extend((uq,vq))
        size=2 if m.bit_count()==1 else 14
        assert m.bit_count() in (1,3)
        values.append(size*(abs(Q(u,uq))+abs(Q(v,vq)))*prod(17 if k==5 else 11 for k in roots))
    D=lcm(*den)
    bound=10*norm*sum(v*D for v in values)
    assert gcd(4*D,prod(P))==1 and int(bound)==bound<prod(P)
    hits={}
    def verify(field,record):
        assert field==record["prime"] and record["chart_B5_p1"]==1 and record["ordinal"]==0
        assert record["routes"]==n and not record["errors"] and not record["leading_residual"]
    inputs=[json.loads(line) for line in p.first_log.read_text().splitlines()]
    verify(P[0],inputs[2])
    assert inputs[3]["leading_residual"]>0 and inputs[3]["ordinal"]==1
    hits[P[0]]=sha(p.first_log)
    for field in P[1:]:
        f=p.replays/f"{field}/residual.jsonl"
        verify(field,obj(f))
        hits[field]=sha(f)
    assert (p.replays/"finished_utc").is_file()
    out={"schema":"11d-ordinary-spacelike-G4-exact-one-remaining-line-v1",
         "spacelike_compensated_G4_characteristic_zero_rank_on_two_direction_slice":1,
         "only_possible_global_ordinary_joint_line":prior["remaining_span_before_generic_matter"][0],
         "Weyl_and_G4_checks_leave_only_corrected_X5_line":True,
         "Rarita_off_cone_check_still_required":True,
         "null_euler_physical_image":[0,0,0],"numerator_bound":str(int(bound)),
         "common_denominator":4*D,"prime_product":str(prod(P)),
         "sources_sha256":raw_hashes,"exact_fields":hits,"literal_scale_route_sha256":sha(route),
         "scope":"All eight exact replays on the generic spacelike fibre certify the four-form identity there. No inference that X has globally regular off-shell F,K; the remaining generic Rarita gate must be checked.",
         "prior_sha256":sha(p.prior),"spacelike_screen_sha256":sha(p.rank_screen)}
    with p.out.open("x") as f:json.dump(out,f,indent=2,sort_keys=True);f.write("\n")
    print("Only possible generic joint line is corrected X5; full spacelike G4 rank is exactly one.")


if __name__=="__main__":
    main()
