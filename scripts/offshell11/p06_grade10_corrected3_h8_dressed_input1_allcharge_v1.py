#!/usr/bin/env python3
"""All-charge input-one target stream for six dressed first-h8 source channels."""

import hashlib
import json
import struct
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
from p06_grade10_full38_post_h4_intersection import rank

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
OLD=P06/"actual-image-curvature-fourform-grade14-h6-six-source-target-rank.json"
JOINT=P06/"actual-image-curvature-fourform-grade10-corrected15-h4-joint-quotient-preflight-v1.json"
JOINT_AUDIT=P06/"actual-image-curvature-fourform-grade10-corrected15-h4-joint-independent-v1.json"
PBW=fock.PBW
OUT=P06/"actual-image-curvature-fourform-grade10-corrected3-h8-dressed-input1-allcharge-v1.json"
INDICES=[16,17,18,30,35,37]
SCALES=[128,128,128,32,8,2]

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def load_unit(path,count):
    blob=path.read_bytes()
    assert blob[:8]==b"P06F14O1"
    n,=struct.unpack_from("<I",blob,8)
    assert n==count and len(blob)==12+12*n
    return list(struct.iter_unpack("<Iq",memoryview(blob)[12:]))

def full_output(after,pbw):
    states,starts,sizes,offsets,matrix=pbw
    inv={s:i for i,s in enumerate(states)}
    out=defaultdict(int)
    for mid,coefficient in after.items():
        i=inv[mid]
        for k in range(sizes[i]):
            j=starts[i]+k
            raw=matrix[offsets[i]+k]
            assert raw%256==0
            factor=raw//256+(660 if i==j else 0)
            if factor:out[states[j]]+=coefficient*factor
    return {int(k):v for k,v in out.items() if v}

def main():
    assert not OUT.exists()
    old,joint,audit=[json.loads(p.read_text()) for p in (OLD,JOINT,JOINT_AUDIT)]
    assert old["passed"] and joint["passed"] and audit["passed"]
    assert audit["input_sha256"][str(JOINT.relative_to(ROOT))]==sha(JOINT)
    assert fock.source_action(0,fock.terms([]))=={}
    pbw=fock.load_pbw()
    archived=[]
    inputs={str(OLD.relative_to(ROOT)):sha(OLD),str(JOINT.relative_to(ROOT)):sha(JOINT),
            str(JOINT_AUDIT.relative_to(ROOT)):sha(JOINT_AUDIT),
            str(PBW.relative_to(ROOT)):sha(PBW)}
    stats=[]
    for source,scale in zip(old["sources"],SCALES):
        path=P06/f"actual-image-curvature-fourform-grade14-{source['name']}-h6-forward-numerator.bin"
        assert sha(path)==source["numerator_sha256"]
        records=load_unit(path,source["unit_terms"])
        assert all(v%scale==0 for _,v in records)
        prepared=fock.terms((m,v//scale) for m,v in records)
        after=defaultdict(int)
        for state,rf in ((0,-2),(32769,1)):
            for mid,v in fock.source_action(state,prepared).items():
                after[mid]+=rf*v
        after={m:v for m,v in after.items() if v} # right-Q on input one
        output=full_output(after,pbw)
        archived.append(output)
        stats.append({"name":source["name"],"unit_terms":len(records),
                      "after_t_support":len(after),"allcharge_output_support":len(output)})
        inputs[str(path.relative_to(ROOT))]=sha(path)
        print(source["name"],len(records),len(output),flush=True)
    all_outputs=sorted(set().union(*(x.keys() for x in archived)))
    dressed={}
    for output in all_outputs:
        old=[x.get(output,0) for x in archived]
        assert old[0]%8==0
        dressed[output]=[old[1],-old[0]//8,*old[2:]]
    branches={}
    for sign in ("plus","minus"):
        b=[[Fraction(x) for x in v] for v in joint["branches"][sign]["conditional_joint_full38_source_basis"]]
        assert len(b)==3
        rows=[]
        for output in all_outputs:
            raw=dressed[output]
            response=[sum(raw[k]*v[INDICES[k]] for k in range(6)) for v in b]
            if any(response):rows.append((output,response))
        witness=[]
        for output,response in rows:
            if rank([r for _,r in witness]+[response],3)>len(witness):
                witness.append((output,response))
        branches[sign]={"dressed_only_rank":len(witness),"nonzero_output_count":len(rows),
                        "dressed_only_witness_rows":[{"output":o,"response":[str(x) for x in r]} for o,r in witness]}
        print(sign,"dressed-only rank",len(witness),"witness",[o for o,_ in witness],flush=True)
    report={"schema":"p06-grade10-corrected3-h8-dressed-input1-allcharge-v1","passed":True,
            "input_state":1,"dressed_source_indices":INDICES,"source_stats":stats,
            "dressed_source_output_rows":[{"output":o,"values":dressed[o]} for o in all_outputs],
            "branches":branches,"input_sha256":inputs,
            "scope":"All-output-charge input1 stream for six dressed h8 source channels and projection on corrected3. Primitive q2 indices1/2/3 are omitted, so projected rank is not a full h8 target rank. Ambient h7 correction remains open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))

if __name__=="__main__":main()
