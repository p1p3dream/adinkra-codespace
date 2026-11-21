#!/usr/bin/env python3
"""Independent direct-action replay of the corrected h12 hidden source line."""

from collections import Counter, defaultdict
from fractions import Fraction
import hashlib
import json
import math
import struct
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import transform
from p06_grade10_selected11_height_quotient_independent_v1 import rank, nullspace


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-full21-input0-independent-v2.json"
PRODUCER = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-hidden-line-input1-probe-v1.json"
BINDER = BASE / "actual-image-curvature-fourform-grade10-h12-h14-selected11-corrected-global-raw-binder-v1.json"
CACHE = BASE / "actual-image-curvature-fourform-grade10-h12-formal-source-cache-v1.json"
BASIS = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
H14_ROWS = [BASE / f"actual-image-curvature-fourform-grade10-h14-full17-row{s}-{t}-dual-v1.json"
            for s,t in ((0,296),(2452,5259))]
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-hidden-line-input1-independent-v1.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def formal(entry):
    path=ROOT/entry["path"]
    assert sha(path)==entry["sha256"]
    blob=path.read_bytes()
    assert blob[:8]==b"P06F14I1"
    n=struct.unpack_from("<I",blob,8)[0]
    assert n==entry["formal_support"] and len(blob)==12+12*n
    rows=dict(struct.iter_unpack("<Iq",blob[12:]))
    assert len(rows)==n
    return rows


def full_pbw(after,pbw,inverse):
    states,starts,sizes,offsets,matrix=pbw
    out=defaultdict(int)
    for state,coeff in after.items():
        index=inverse[state]
        for j in range(sizes[index]):
            dest=starts[index]+j
            raw=matrix[offsets[index]+j]
            assert raw%256==0
            factor=raw//256+(660 if dest==index else 0)
            if factor:
                out[states[dest]]+=coeff*factor
    return {state:value for state,value in out.items() if value}


def digest(rows):
    h=hashlib.sha256()
    for state,value in sorted(rows.items()):
        h.update(f"{state}:{value}\n".encode())
    return h.hexdigest()


def primitive(values):
    den=math.lcm(*(x.denominator for x in values))
    integers=[int(x*den) for x in values]
    g=math.gcd(*integers)
    return [x//g for x in integers]


def main():
    assert not OUT.exists()
    paths=[PRIMARY,PRODUCER,BINDER,CACHE,BASIS,GAMMA,fock.PBW,*H14_ROWS]
    data={p:json.loads(p.read_text()) for p in paths if p.suffix==".json"}
    assert all(row["passed"] for row in data.values())
    for name,expected in data[PRODUCER]["input_sha256"].items():
        assert sha(ROOT/name)==expected
    entries={x["index"]:x for x in data[CACHE]["entries"]}
    gamma=np.frombuffer(GAMMA.read_bytes(),dtype="<i2",count=11*32*32,
                        offset=72).astype(np.int64).reshape(11,32,32)
    h=np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    local=[(int(h[i,i]),int(h[i,16+i]),int(h[16+i,i]),int(h[16+i,16+i]))
           for i in range(16)]
    assert all(a*d-b*c==2 for a,b,c,d in local)
    inverse_local=[(a,c,b,d) for a,b,c,d in local]
    pbw=fock.load_pbw()
    pbw_inverse={state:i for i,state in enumerate(pbw[0])}
    assert len(pbw_inverse)==65536
    rights={state:right_q.right_charge_input(state) for state in (0,1)}
    assert rights[0]=={32768:-1} and rights[1]=={0:-2,32769:1}
    reports={}
    for sign in ("plus","minus"):
        basis=[[Fraction(x) for x in col] for col in
               data[BASIS]["branches"][sign]["remaining_full38_source_basis"]]
        # Recover numeric pivot rows from the producer, then verify their rank
        # against the independently verified pivot outputs.
        ppath=BASE/"actual-image-curvature-fourform-grade10-h12-selected11-full21-input0-raw-rank-v2.json"
        prod=json.loads(ppath.read_text())
        assert prod["branches"][sign]["complete_input0_h12_pivot_outputs"]==data[PRIMARY]["branches"][sign]["complete_input0_raw_pivot_outputs"]
        numeric=[[Fraction(x) for x in row] for row in
                 prod["branches"][sign]["complete_input0_h12_pivot_rows_on_selected11"]]
        assert rank(numeric,11)==8
        h14=[[sum(Fraction(x)*col[i] for i,x in enumerate(data[path]["full38_raw_target_row"]))
              for col in basis] for path in H14_ROWS]
        assert rank(numeric+h14,11)==10
        kernel=nullspace(numeric+h14,11)
        assert len(kernel)==1
        source=primitive([sum(kernel[0][j]*basis[j][i] for j in range(11))
                          for i in range(38)])
        expected=data[PRODUCER]["branches"][sign]
        assert source==expected["primitive_full38_source_line"]
        active=[i for i in entries if source[i]]
        assert active==expected["h12_active_indices"]
        assert rank(basis+[[Fraction(x) for x in source]],38)==11
        after={0:defaultdict(int),1:defaultdict(int)}
        supports={}
        for index in active:
            entry=entries[index]
            records=formal(entry)
            split_num=transform(records,inverse_local,entry["radical_degree"])
            assert all(value%2==0 for value in split_num.values())
            split={mask:value//2 for mask,value in split_num.items() if value}
            expanded=transform(split,local)
            divisor=1<<(entry["formal_degree"]//2)
            assert 512%divisor==0
            for mask,coefficient in expanded.items():
                weighted=source[index]*coefficient*(512//divisor)
                if not weighted:
                    continue
                for input_state,right in rights.items():
                    for state,right_coeff in right.items():
                        action,target=fock.direct_term_action(mask,state)
                        if action:
                            after[input_state][target]+=weighted*right_coeff*action
            supports[str(index)]={"formal":len(records),"split":len(split),
                                   "expanded_unit":len(expanded),"unit_divisor":divisor}
            assert supports[str(index)]==expected["source_supports"][str(index)]
        outputs={}
        for input_state in (0,1):
            pre={state:value for state,value in after[input_state].items() if value}
            numer=full_pbw(pre,pbw,pbw_inverse)
            assert all(value%512==0 for value in numer.values())
            full={state:value//512 for state,value in numer.items() if value}
            meta=expected["outputs"][str(input_state)]
            assert len(full)==meta["support"]
            assert digest(full)==meta["all_charge_output_sha256"]
            hist=dict(Counter(str(abs(fock.charge(state))) for state in full))
            assert hist==meta["absolute_charge_histogram"]
            assert [[state,value] for state,value in sorted(full.items())[:12]]==meta["first_nonzero_cells"]
            if input_state==0:
                assert not full
            else:
                assert full.get(282,0)!=0
            outputs[str(input_state)]={"support":len(full),"sha256":digest(full),
                                       "row282":full.get(282,0)}
        reports[sign]={"primitive_line":source,"active_indices":active,
                       "channel_supports":supports,"outputs":outputs,
                       "selected11_input0_plus_two_h14_rank":10,
                       "input1_hidden_line_nonzero":True}
    report={"schema":"p06-grade10-h12-selected11-hidden-line-input1-independent-v1",
            "passed":True,"branches":reports,
            "input_sha256":{str(path.relative_to(ROOT)):sha(path) for path in paths+
                             [BASE/"actual-image-curvature-fourform-grade10-h12-selected11-full21-input0-raw-rank-v2.json"]+
                             [ROOT/entries[i]["path"] for i in entries]},
            "scope":"Independent direct term-action replay of the complete h12 source on the one-dimensional kernel of input0 raw rows and two h14 literal raw rows. Input1 has nonzero full unfiltered PBW output, establishing global h12 rank9 and joint raw rank11 by the source-coordinate upper bound. Ambient h11/h13 correction quotients and selector remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":
    main()
