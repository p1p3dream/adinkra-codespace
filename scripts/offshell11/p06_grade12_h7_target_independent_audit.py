#!/usr/bin/env python3
"""Independent selected and off-row grade12 h7 dual target audit."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_selector_exterior_block_rotor import transform as rotor_transform
from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = P06 / "actual-image-curvature-fourform-grade12-h7-twelve-source-manifest.json"
PRIMARY = P06 / "actual-image-curvature-fourform-grade12-h7-twelve-source-dual-target-preflight.json"
SCALE = P06 / "actual-image-curvature-fourform-grade12-h7-geometric-scale-independent-audit.json"
BRIDGE = P06 / "actual-image-curvature-fourform-grade12-h7-geometric-scale-bridge.json"
OUT = P06 / "actual-image-curvature-fourform-grade12-h7-target-independent-audit.json"
SELECTED = ((54817,26898),(27031,5739),(5737,5739),(2452,1641))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path, magic):
    blob = path.read_bytes()
    assert blob[:8] == magic
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12+12*n
    return dict(struct.unpack_from("<Iq", blob, 12+12*i) for i in range(n))


def words(source, target, degree):
    diff = source ^ target
    changed = diff.bit_count()
    if changed > degree or (degree-changed)&1:
        return
    base = 0
    equal = []
    for bit in range(16):
        if diff & (1<<bit):
            base |= 1<<(bit if source&(1<<bit) else 31-bit)
        else:
            equal.append(bit)
    for pairs in itertools.combinations(equal,(degree-changed)//2):
        mask = base
        for bit in pairs:
            mask |= (1<<bit)|(1<<(31-bit))
        yield mask


def main():
    manifest,primary,scale,bridge = [json.loads(p.read_text()) for p in (MANIFEST,PRIMARY,SCALE,BRIDGE)]
    assert all(x["passed"] for x in (manifest,primary,scale,bridge))
    blob=fock.GAMMA.read_bytes()
    gamma=np.frombuffer(blob,dtype="<i2",count=11*32*32,
                        offset=72).astype(np.int64).reshape(11,32,32)
    forward=np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    inverse=np.eye(32,dtype=np.int64)-gamma[0]@(gamma[1]+gamma[6])
    assert np.array_equal(forward@inverse,2*np.eye(32,dtype=np.int64))
    sources={}
    for item in manifest["entries"]:
        path=ROOT/item["payload"]
        assert sha(path)==item["payload_sha256"]
        sources[item["name"]]=(item,read(path,item["payload_magic"].encode()))
    # Independently regenerate formal-only q2 source coordinates from archived
    # cyclic payloads, then compare the saved formal bytes.
    q2_formal={}
    for name,source_name in (("q2-theta16-00010-extra","q2-theta16-00010-copy1-longitudinal.bin"),
                             ("q2-theta16-10100","q2-theta16-10100-longitudinal.bin")):
        path=P06/f"actual-image-curvature-fourform-grade12-{source_name}"
        positive=reconstruct(read(path,b"P06PSGH1"),16,-1)
        for root in (2,1,0):positive=source_step(positive,root,False)
        formal=formal_from_theta(positive,16)
        assert formal==sources[name][1]
        q2_formal[name]=formal
    # Geometric q2 also gets a direct formal check rather than trusting its
    # normalized split payload alone.
    geometric_path=P06/"actual-image-curvature-fourform-grade12-q2-theta16-00010-longitudinal.bin"
    positive=reconstruct(read(geometric_path,b"P06PSGH1"),16,-1)
    for root in (2,1,0):positive=source_step(positive,root,False)
    q2_formal["q2-theta16-00010"]=formal_from_theta(positive,16)

    pbw=fock.load_pbw(); states,starts,sizes,offsets,matrix=pbw
    reverse={out:[] for _,out in SELECTED}
    for i,state in enumerate(states):
        for j in range(sizes[i]):
            idx=starts[i]+j;out=states[idx]
            if out not in reverse:continue
            raw=matrix[offsets[i]+j]
            assert raw%256==0
            coeff=raw//256+(660 if idx==i else 0)
            if coeff:reverse[out].append((state,coeff))
    for row in reverse.values():row.sort()
    results=[]
    for inp,out in SELECTED:
        right=right_q.right_charge_input(inp)
        values={}
        for degree,radical in ((16,7),(12,5),(8,3),(4,1)):
            functional=defaultdict(int)
            for right_state,right_coeff in right.items():
                for middle,factor in reverse[out]:
                    for word in words(right_state,middle,degree):
                        coefficient=fock.source_action(right_state,fock.terms([(word,1)])).get(middle,0)
                        if coefficient:functional[word]+=right_coeff*factor*coefficient
            functional={key:value for key,value in functional.items() if value}
            dual=rotor_transform(functional,forward.T)
            dual={mask:value for mask,value in dual.items()
                  if (mask&65535).bit_count()==radical}
            formal_dual=rotor_transform(dual,inverse.T) if degree==16 else None
            for name,(item,source) in sources.items():
                if item["formal_degree"]!=degree or item["radical_degree"]!=radical:
                    continue
                scale_factor=1<<(degree//2)
                if item["mode"]=="split":
                    numerator=sum(value*dual.get(mask,0) for mask,value in source.items())
                    assert numerator%scale_factor==0
                    result=numerator//scale_factor
                else:
                    numerator=sum(value*formal_dual.get(mask,0) for mask,value in source.items())
                    assert numerator%(2*scale_factor)==0
                    result=numerator//(2*scale_factor)
                if name in q2_formal and item["mode"]=="split":
                    direct=sum(value*formal_dual.get(mask,0)
                               for mask,value in q2_formal[name].items())
                    assert direct%(2*scale_factor)==0
                    assert result==direct//(2*scale_factor)
                values[name]=result
        saved=next((row for row in primary["rows"] if row["input"]==inp and row["output"]==out),None)
        if saved is not None:
            assert values==saved["source_values"]
        else:
            control=next(row for row in bridge["four_independent_row_checks"]
                         if row["input"]==inp and row["output"]==out)
            assert values["q2-theta16-00010"]==control["direct_formal_dual"]
        results.append({"input_output":[inp,out],"source_values":values,
                        "Fhat_reverse_row":reverse[out]})
        print(inp,out,values,flush=True)
    report={"schema":"p06-grade12-h7-target-independent-audit-v1","passed":True,
            "rows":results,
            "input_sha256":{str(path.relative_to(ROOT)):sha(path)
                            for path in (MANIFEST,PRIMARY,SCALE,BRIDGE,fock.PBW)},
            "scope":"Independent four selected/off-row h7 Fhat-right-Q targets across all twelve source columns by PBW reverse, unit Clifford action and Python dual exterior rotor. Both formal-only q2 sources and geometric q2 are also reconstructed from cyclic payloads and paired through a second inverse-transpose rotor, bypassing split bytes. No ambient h6 correction or selector rank inference."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":main()
