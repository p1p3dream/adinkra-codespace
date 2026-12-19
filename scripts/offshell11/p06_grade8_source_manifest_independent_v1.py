#!/usr/bin/env python3
"""Independent source-only audit of the grade-eight highest and cyclic canaries."""

from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import struct
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"scripts"))
sys.path.insert(0,str(Path(__file__).resolve().parent))
from p06_psi_gamma_traceless_highest import source_step
from p06_grade16_aux_hook_cyclic import metric,reverse,weight
from p06_curvature_fourform_theta28_scalar_gate import sign
from generate_level18_direct_kernels import half_groups,highest,weight_basis

P06=ROOT/"docs/11d-offshell-work/P06"
MANIFEST=P06/"actual-image-curvature-fourform-grade8-complete18-highest-manifest-v1.json"
CANARY=P06/"actual-image-curvature-fourform-grade8-q1-theta10-cyclic-canary-v1.json"
OUT=P06/"actual-image-curvature-fourform-grade8-source-manifest-independent-v1.json"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def sparse(path,magic):
    blob=path.read_bytes()
    assert blob[:8]==magic
    count=struct.unpack_from("<I",blob,8)[0]
    assert len(blob)==12+12*count
    rows=[struct.unpack_from("<Iq",blob,12+12*i) for i in range(count)]
    assert rows==sorted(rows) and len({mask for mask,_ in rows})==count
    return dict(rows)


def rank_mod(states,prime):
    basis={}
    for mask in sorted(set().union(*(state.keys() for state in states))):
        row={i:state.get(mask,0)%prime for i,state in enumerate(states)
             if state.get(mask,0)%prime}
        while row:
            pivot=min(row)
            if pivot not in basis:
                inv=pow(row[pivot],-1,prime)
                basis[pivot]={i:value*inv%prime for i,value in row.items()}
                break
            factor=row[pivot]
            for i,value in basis[pivot].items():
                updated=(row.get(i,0)-factor*value)%prime
                if updated:
                    row[i]=updated
                else:
                    row.pop(i,None)
        if len(basis)==len(states):
            break
    return len(basis)


def cyclic_direct(source,theta):
    result={};phases=set()
    opposite_sign=-1 if (theta*(theta-1)//2)&1 else 1
    d=32-theta
    for mask,coefficient in source.items():
        factor=opposite_sign
        for index in range(32):
            if mask>>index&1:
                factor*=sign(index)
        opposite=reverse(mask)
        input_mask=opposite^0xffffffff
        formal=reverse(input_mask)
        assert formal.bit_count()==d
        phase=-1 if (sum(index for index in range(32) if formal>>index&1)+d*(d+1)//2)&1 else 1
        for index in range(32):
            if formal>>index&1:
                phase*=sign(index)
        phase*=(-1 if (d*(d-1)//2)&1 else 1)
        for index in range(32):
            if input_mask>>index&1:
                phase*=metric(index if index<16 else 31-index)
        phases.add(phase)
        result[input_mask]=phase*factor*coefficient
    assert len(result)==len(source)
    return result,sorted(phases)


def main():
    assert not OUT.exists()
    manifest=json.loads(MANIFEST.read_text())
    canary=json.loads(CANARY.read_text())
    assert digest(MANIFEST)=="9f0c94654acf8b5868bdd623e27846778fc98e56b1002eddbd669a3de5e97e1c"
    assert digest(CANARY)=="69a419400643c70f98678c382395b26308849adbfc6dd960294428ba368e3f39"
    assert manifest["passed"] and canary["passed"] and len(manifest["entries"])==18
    for relative,expected in manifest["input_sha256"].items():
        assert digest(ROOT/relative)==expected
    for relative,expected in canary["input_sha256"].items():
        assert digest(ROOT/relative)==expected
    groups=defaultdict(list)
    for item in manifest["entries"]:
        path=ROOT/item["highest_payload"]
        assert digest(path)==item["highest_payload_sha256"]
        state=sparse(path,b"P06G08H1")
        assert len(state)==item["highest_support"] and path.stat().st_size==item["highest_bytes"]
        assert all(mask.bit_count()==item["theta"] and coefficient for mask,coefficient in state.items())
        assert all(not source_step(state,root,True) for root in range(5))
        groups[item["theta"],item["irrep"]].append(state)
    assert sum(len(values) for values in groups.values())==18
    for item in manifest["group_ranks"]:
        states=groups[item["theta"],item["irrep"]]
        assert len(states)==item["copies"]
        for prime in (1000000007,2147483647):
            assert rank_mod(states,prime)==item["modular_ranks"][str(prime)]==len(states)
    assert sum(item["highest_bytes"] for item in manifest["entries"])==manifest["total_highest_payload_bytes"]
    q1=groups[10,"00100"][0]
    assert len(q1)==2002 and all(weight(mask)==(2,2,2,0,0) for mask in q1)
    primitive,phase=cyclic_direct(q1,10)
    assert phase==[-1] and primitive==sparse(ROOT/canary["primitive_channel"]["payload"],b"P06PSGH1")
    assert len(primitive)==2002 and sum(map(abs,primitive.values()))==2002
    archive=ROOT/"data/eleven_dimensional_spinor_bridge/level14_00100_highest_weight_kernel_1.i16le"
    basis=weight_basis(14,highest("00100"),half_groups(0),half_groups(16))
    blob=archive.read_bytes()
    assert len(blob)==2*len(basis)
    dressed={mask:value for mask,value in zip(basis,struct.unpack("<"+"h"*len(basis),blob)) if value}
    assert len(dressed)==275808
    archived,archived_phase=cyclic_direct(dressed,14)
    old=P06/"actual-image-curvature-fourform-grade12-q1-theta14-00100-copy1-longitudinal.bin"
    assert archived_phase==[-1] and archived==sparse(old,b"P06PSGH1")
    assert canary["common_physical_field_at_s1"]=={"primitive_i_p_A":"1/2 B","dressed_s_i_p_A":"1/2 B"}
    report={"schema":"p06-grade8-source-manifest-independent-v1","passed":True,
            "primitive_highest_count":18,"all_five_raising_residuals_zero":True,
            "two_prime_group_ranks_exact":True,"q1_positive_and_cyclic_support":2002,
            "q1_cyclic_phase":phase,"dressed_archived_bridge_terms":275808,
            "physical_field_at_s1":"B/2",
            "input_sha256":{str(path.relative_to(ROOT)):digest(path) for path in (MANIFEST,CANARY,archive,old)},
            "scope":"Source-only highest basis and first primitive cyclic bridge audit. No longitudinal descent for other channels, nonnull C/Fhat, GPU, or selector claim."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(digest(OUT))


if __name__=="__main__":
    main()
