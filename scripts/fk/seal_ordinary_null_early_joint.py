#!/usr/bin/env python3
"""Replay the exact 57-dimensional ordinary null joint certificate and physical checks."""
from argparse import ArgumentParser
from pathlib import Path
from collections import defaultdict
from hashlib import sha256
import json
import numpy as np

from audit_ordinary_null_weyl_rank import rank
from continue_ordinary_null_joint_from_fourform import accept,write
from extend_ordinary_weyl_null_prime_replay import rows
from replay_ordinary_null_weyl_dependencies import check_null_chart,sha


def obj(p):
    return json.loads(p.read_text())


def combine(*items):
    z=defaultdict(lambda:[0,0])
    for scale,vector in items:
        for j,x,y in vector:
            z[j][0]+=scale*x
            z[j][1]+=scale*y
    return [[j,*q] for j,q in sorted(z.items()) if any(q)]


def main():
    p=ArgumentParser(description=__doc__)
    for name in ("family_root","output"):p.add_argument(name,type=Path)
    a=p.parse_args()
    full=a.family_root/"ordinary-null-weyl-77"
    wfile=full/"exact-weyl/sealed-rank-36.json"
    gpath=full/"matter/exact-weyl-stage/early-joint-57"
    folder=gpath/"certificates"
    rr=full/"matter/compensated-rarita-stage/routes"
    tables=full/"exact-weyl/archive/tables.bin"
    schedule=full/"exact-weyl/archive/ordinary-p0-schedule.json"
    groute=full/"matter/ordinary-G4-with-null-scale.txt"
    check_null_chart(tables)
    w=obj(wfile);g=obj(gpath/"g4-projection.json")
    assert sha(wfile)==g["weyl_seal_sha256"] and sha(groute)==g["scale_completed_route_sha256"]
    wbasis={v["free_column"]:v["vector"] for v in w["kernel_basis"]}
    prime=1073741783
    field=g["fields"][str(prime)]
    measured=g["covered_free_columns"]
    assert len(measured)==21 and field["rank"]==15
    cols=field["pivot_free_columns"]
    packets=[]
    for j in cols:
        packet,h=rows(gpath/f"g4-minor/dep{j}",prime,0)
        assert h==g["per_basis_measurement"][str(j)]["projections"][str(prime)]
        packets.append(packet)
    xx=np.stack(packets,axis=1)[field["buckets"]]
    ir,ic,d=rank(xx,prime)
    assert ir==ic==list(range(15)) and d==field["determinant"] and any(d)
    gjoint={v["free_column"]:v for v in g["vectors"]}
    traces=g["exact_zero_basis_columns"]
    assert traces==[15,17,19,21]
    assert set(gjoint)-set(traces)=={2,18}
    source=[]
    for j in traces:
        f=full/f"terminal-sources/exact-source-column-{j:02}.json"
        c=obj(f)
        assert c["column"]==j and c["compact_terms"]==0
        assert c["rows_sha256"]==sha256(b"").hexdigest()
        assert c["schedule_sha256"]==sha(schedule)
        assert gjoint[j]["vector"]==wbasis[j]==[[j,1,0]]
        source.append({"column":j,"sha256":sha(f)})
    v=gjoint[2]["vector"]
    u=gjoint[18]["vector"]
    assert v==[[0,6,0],[1,-1,0],[2,1,0]]
    assert u==[[0,-24,0],[1,-4,0],[16,-1,0],[18,1,0]]
    assert all(wbasis[j]==[[j,1,0]] for j in (0,1,2,16,18))
    for f,z,label in ((folder/"first-G4",v,0),(folder/"rarita/new-dep18-G4",u,18)):
        test=accept(f,{"vector":z,"free_column":label},groute,"four-form",tables,schedule)
        assert test["literal_identity"]
    # The six G4 zeros have distinct nonzero free coordinates modulo
    # the 15 four-form pivot columns, so the G4 subspace rank is exact.
    assert set(measured)-set(cols)==set(gjoint)
    assert all(set(j for j,_,_ in q["vector"])-set(cols)=={k} for k,q in gjoint.items())
    cut=obj(rr/"compiled.json")
    assert cut["probes"][3]["combined_routes"]==0 and not (rr/"probe-3.txt").stat().st_size
    r0=rr/"probe-0.txt"
    assert not accept(folder/"rarita/pilot/probe0",{"vector":v,"free_column":0},
                      r0,"rarita",tables,schedule)["literal_identity"]
    cancellation=combine((4,v),(1,u))
    attest=[]
    for i in range(3):
        r=rr/f"probe-{i}.txt"
        assert cut["probes"][i]["sha256"]==sha(r)
        test=accept(folder/f"rarita/cancellation/probe{i}",{"vector":cancellation,"free_column":18},
                    r,"rarita",tables,schedule)
        assert test["literal_identity"]
        attest.append(test["sha256"])
    original=a.family_root/"ordinary-weyl-candidate/sealed.json"
    euler=original.with_name("physical-euler-exclusion-v2.json")
    o=obj(original);e=obj(euler)
    vector=[[q["column"],q["coefficient"],0] for q in o["verified_sources"]]
    assert o["ordinary_highest_Weyl_zero_in_characteristic_zero"]
    assert e["independently_checked_input_sha256"]["sealed.json"]==sha(original)
    assert combine((1,vector),(1,cancellation))==[[15,-1,0],[17,1,0]]
    assert e["physical_curvature_image_in_coupled_Euler_complex"]==[0,0,0]
    assert e["metric_selector_diagonal_rank_on_Rarita"]==128
    assert e["reverse_gravitino_flux_rank_on_Maxwell"]==84
    result={"schema":"11d-exact-direct-ordinary-null-early-joint-certificate-v1",
            "measured_independent_source_directions":57,"ordinary_joint_rank_on_measured_directions":52,
            "ordinary_joint_rank_lower_bound_on_77":52,
            "independent_kernel_basis_on_measured_directions":[[[j,1,0]] for j in traces]+[cancellation],
            "combined_kernel_physical_curvature_image_in_coupled_Euler":[0,0,0],
            "four_form_minor":field,"weyl_rank":w["rank_characteristic_zero"],
            "rarita_rank_on_early_G4_kernel":1,"weyl_seal_sha256":sha(wfile),
            "source_zero_certificates":source,
            "rarita_cancellation_replay_sha256":attest,
            "coupled_Euler_certificate_sha256":sha(euler),
            "scope":"21 independent exact Weyl kernel directions plus 36 Weyl pivot directions. Remaining Weyl directions and generic off-shell F/K are not included."}
    write(a.output,result)
    print("57 source directions: exact joint rank 52; physical curvature image of the five-dimensional joint kernel is zero.")


if __name__=="__main__":
    main()
