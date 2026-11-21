#!/usr/bin/env python3
"""Independent full-PBW dual row1-to3 on the grade10 common source line."""

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade14_h8_q1_dual_target_probe import allowed_masks
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source, transform

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
LINE = BASE / "actual-image-curvature-fourform-grade10-h12-h14-common-jet-kernel-image-v1.json"
PRODUCER = BASE / "actual-image-curvature-fourform-grade10-h10-common-line-full-pbw-preflight-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade10-h10-common-line-row1-3-dual-independent-v1.json"
BLOCKS = ((0,10),(8,8),(9,8),(24,6),(33,4),(36,2))


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    manifest,line,producer = [json.loads(p.read_text()) for p in (MANIFEST,LINE,PRODUCER)]
    assert all(x["passed"] for x in (manifest,line,producer))
    states,starts,sizes,offsets,matrix = fock.load_pbw()
    inverse = {state:i for i,state in enumerate(states)}
    target_index = inverse[3]
    reverse = []
    for i,state in enumerate(states):
        for j in range(sizes[i]):
            if starts[i]+j != target_index:
                continue
            raw=matrix[offsets[i]+j]
            assert raw%256==0
            factor=raw//256+(660 if i==target_index else 0)
            if factor:
                reverse.append((state,factor))
    assert reverse == [(3,580)]
    right=right_q.right_charge_input(1)
    assert right=={0:-2,32769:1}
    blob=GAMMA.read_bytes()
    assert blob[:8]==b"SQPGATE1"
    gamma=np.frombuffer(blob,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    clifford=gamma[0]@(gamma[1]+gamma[6])
    local=[]
    for matrix32 in (np.eye(32,dtype=np.int64)+clifford,np.eye(32,dtype=np.int64)-clifford):
        local.append([(int(matrix32[i,i]),int(matrix32[16+i,i]),
                       int(matrix32[i,16+i]),int(matrix32[16+i,16+i])) for i in range(16)])
    assert all(a*d-b*c==2 for block in local for a,b,c,d in block)
    duals={}
    values={}
    rows=[]
    for index,n in BLOCKS:
        item=manifest["ordered_columns"][index]
        degree=item["formal_degree"]
        key=degree,n
        if key not in duals:
            unit=defaultdict(int)
            for state,qcoef in right.items():
                for mask in allowed_masks(state,3,degree):
                    factor,out=fock.direct_term_action(mask,state)
                    if factor:
                        assert out==3
                        unit[mask]+=580*qcoef*factor
            unit={mask:value for mask,value in unit.items() if value}
            split=transform(unit,local[0],n)
            dual=transform(split,local[1])
            assert dual
            duals[key]=dual
            print('dual',key,len(unit),len(split),len(dual),flush=True)
        formal=formal_source(item)
        numerator=sum(value*duals[key].get(mask,0) for mask,value in formal.items())
        divisor=1<<(degree//2+1)
        assert numerator%divisor==0
        value=numerator//divisor
        values[index]=value
        rows.append({"source_index":index,"name":item["name"],"formal_degree":degree,
                     "radical_degree":n,"formal_support":len(formal),
                     "dual_formal_support":len(duals[key]),"row_value":value,
                     "cyclic_payload_sha256":item["payload_sha256"]})
        print('source',index,value,flush=True)
    responses={}
    for branch in ('plus','minus'):
        source=line['branches'][branch]['primitive_full38_source_line']
        response=sum(source[index]*value for index,value in values.items())
        expected=next(e for e in producer['branches'][branch] if e['input']==1)
        assert expected['right_q']==[list(x) for x in sorted(right.items())]
        assert expected['full_fhat_outputs']==[[3,response]]
        responses[branch]=response
    report={"schema":"p06-grade10-h10-common-line-row1-3-dual-independent-v1",
            "passed":True,"source_rows":rows,"common_line_responses":responses,
            "unit_input":1,"fhat_output":3,"reverse_pbw_row":[[3,580]],
            "bindings":{str(p.relative_to(ROOT)):sha(p) for p in (MANIFEST,LINE,PRODUCER,GAMMA,fock.PBW)},
            "scope":"Independent exact one-literal-row full-PBW dual contraction on six h10 source channels and the common h12/h14 source line. Right-Q input1, PBW output3 diagonal580, pair-factorized exterior transpose, common A-prime /2 and degree normalization are replayed. Ambient h9 correction and selector compatibility remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(OUT.relative_to(ROOT),sha(OUT))


if __name__=='__main__':main()
