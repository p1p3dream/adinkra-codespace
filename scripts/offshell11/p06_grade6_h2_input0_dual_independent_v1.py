#!/usr/bin/env python3
"""Independent dual replay of four full-forward height-two rank witnesses."""

import hashlib
import json
import struct
import subprocess
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade14_h8_q1_dual_target_probe import allowed_masks, read, write

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
JETS = P06 / "actual-image-curvature-fourform-grade6-h2-first-jets-v2.json"
FORWARD = P06 / "actual-image-curvature-fourform-grade6-h2-input0-full-output-v1.json"
EXE = ROOT / "results/p06_grade14_filtered_rotor_generic"
OUT = P06 / "actual-image-curvature-fourform-grade6-h2-input0-dual-independent-v1.json"
ROWS = ((0,4082),(0,6122),(0,7100),(0,8186))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    jets = json.loads(JETS.read_text())
    forward = json.loads(FORWARD.read_text())
    assert jets["passed"] and forward["passed"] and jets["h2_possible_indices"] == [25,26,27,43]
    assert [(row["input"],row["output"]) for row in forward["rank_witnesses"]] == list(ROWS)
    groups = defaultdict(list)
    for item in jets["records"]:
        path = ROOT / item["jet_payload"]
        assert sha(path) == item["jet_payload_sha256"]
        key = (32-item["theta"], item["radical_degree"])
        groups[key].append((item["index"],read(path,b"P06H06J1")))
    assert {key:len(value) for key,value in groups.items()} == {(14,2):3,(10,0):1}
    gb = fock.GAMMA.read_bytes()
    assert gb[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gb,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    transpose = (np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])).T
    opts = []
    for j in range(32):
        choice = [(i,int(transpose[i,j])) for i in range(32) if transpose[i,j]]
        assert len(choice)==2 and choice[0][0]<16<=choice[1][0]
        opts.extend((*choice[0],*choice[1]))
    options = P06 / "actual-image-curvature-fourform-grade6-h2-input0-dual-options-v1.bin"
    assert not options.exists()
    options.write_bytes(struct.pack("<128i",*opts))
    states,starts,sizes,offsets,matrix = fock.load_pbw()
    wanted = {out for _,out in ROWS}
    reverse = {out:[] for out in wanted}
    for index,state in enumerate(states):
        for j in range(sizes[index]):
            out_index = starts[index]+j
            out = states[out_index]
            if out not in wanted:
                continue
            raw = matrix[offsets[index]+j]
            assert raw%256==0
            factor = raw//256+(660 if out_index==index else 0)
            if factor:
                reverse[out].append((state,factor))
    rows = []
    for inp,out in ROWS:
        right = right_q.right_charge_input(inp)
        values, supports = {}, {}
        for (degree,radical),sources in groups.items():
            functional = defaultdict(int)
            for state,right_factor in right.items():
                for intermediate,fhat_factor in reverse[out]:
                    for mask in allowed_masks(state,intermediate,degree):
                        coefficient = fock.source_action(state,fock.terms([(mask,1)])).get(intermediate,0)
                        if coefficient:
                            functional[mask] += right_factor*fhat_factor*coefficient
            functional = {mask:value for mask,value in functional.items() if value}
            input_path = P06 / f"actual-image-curvature-fourform-grade6-h2-input0-dual-{inp}-{out}-d{degree}-input-v1.bin"
            output_path = P06 / f"actual-image-curvature-fourform-grade6-h2-input0-dual-{inp}-{out}-d{degree}-n{radical}-v1.bin"
            assert not input_path.exists() and not output_path.exists()
            write(input_path,b"P06F14I1",functional)
            subprocess.run([str(EXE),str(input_path),str(options),str(output_path),str(radical)],
                           check=True,capture_output=True)
            dual = read(output_path,b"P06F14O1")
            scale = 1<<(degree//2)
            supports[f"d{degree}n{radical}"] = [len(functional),len(dual)]
            for index,source in sources:
                numerator = sum(source.get(mask,0)*coefficient for mask,coefficient in dual.items())
                values[str(index)] = numerator
        expected = next(row for row in forward["rank_witnesses"]
                        if (row["input"],row["output"]) == (inp,out))
        assert [values[str(index)] for index in (25,26,27,43)] == expected["four_source_values"]
        rows.append({"input":inp,"output":out,"source_values":values,
                     "functional_supports":supports,
                     "fhat_reverse_row":[list(value) for value in reverse[out]]})
        print(inp,out,values,flush=True)
    report = {"schema":"p06-grade6-h2-input0-dual-independent-v1","passed":True,
              "source_indices":[25,26,27,43],"rows":rows,
              "normalization":"Unscaled integer rotor numerators agree exactly with independent full-forward source outputs. Physical column denominators are 128 for d14 N2 and 32 for d10 N0.",
              "input_sha256":{str(path.relative_to(ROOT)):sha(path)
                              for path in (JETS,FORWARD,EXE,fock.GAMMA,fock.PBW,options)},
              "scope":"Independent graded-right-Q, PBW-left-reverse and transpose-rotor exact replay of all four input-zero height-two source rank witnesses. The separate complete N1 ambient zero check makes them necessary selector rows; higher heights remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),flush=True)


if __name__ == "__main__":
    main()
