#!/usr/bin/env python3
"""Independent full21 h12 input-zero source transport and raw target projection."""

from collections import Counter, defaultdict
from fractions import Fraction
import gc
import hashlib
import json
import struct
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import transform
from p06_grade10_selected11_height_quotient_independent_v1 import rank, nullspace


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-full21-input0-raw-rank-v2.json"
CACHE = BASE / "actual-image-curvature-fourform-grade10-h12-formal-source-cache-v1.json"
MANIFEST = BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
BASIS = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
IMAGE = BASE / "actual-image-curvature-fourform-grade10-selected11-image-quotient-preflight-v1.json"
OLD_FACTOR = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-image-factor-linear-algebra-v1.json"
RETRACTION = BASE / "actual-image-curvature-fourform-grade10-h12-nine-pivot-projection-retraction-v2.json"
COUNTER = BASE / "actual-image-curvature-fourform-grade10-h12-full21-omitted-channel-canary-independent-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
CANARIES = [BASE / f"actual-image-curvature-fourform-grade10-h12-full21-row0-{out}-dual-{ver}.json"
            for out,ver in ((2,"independent-v1"),(32771,"independent-v1"),
                            (33641,"v1"),(872,"v1"))]
H14_ROWS = [BASE / f"actual-image-curvature-fourform-grade10-h14-full17-row{s}-{t}-dual-v1.json"
            for s,t in ((0,296),(2452,5259))]
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-full21-input0-independent-v2.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def formal_records(entry):
    path = ROOT/entry["path"]
    assert sha(path)==entry["sha256"]
    blob=path.read_bytes()
    assert blob[:8]==b"P06F14I1"
    count=struct.unpack_from("<I",blob,8)[0]
    assert count==entry["formal_support"] and len(blob)==12+12*count
    records=dict(struct.iter_unpack("<Iq",blob[12:]))
    assert len(records)==count
    return records


def output_hash(records):
    digest=hashlib.sha256()
    for state,value in sorted(records.items()):
        digest.update(f"{state}:{value}\n".encode())
    return digest.hexdigest()


def full_pbw(after,pbw,inverse):
    states,starts,sizes,offsets,matrix=pbw
    result=defaultdict(int)
    for state,coefficient in after.items():
        row=inverse[state]
        for shift in range(sizes[row]):
            target=starts[row]+shift
            raw=matrix[offsets[row]+shift]
            assert raw%256==0
            value=raw//256+(660 if target==row else 0)
            if value:
                result[states[target]]+=coefficient*value
    return {state:value for state,value in result.items() if value}


def main():
    assert PRODUCER.exists() and not OUT.exists()
    paths=[PRODUCER,CACHE,MANIFEST,BASIS,IMAGE,OLD_FACTOR,RETRACTION,COUNTER,GAMMA,fock.PBW,
           *CANARIES,*H14_ROWS]
    data={path:json.loads(path.read_text()) for path in paths if path.suffix==".json"}
    assert all(item["passed"] for item in data.values())
    for name,digest in data[PRODUCER]["input_sha256"].items():
        assert sha(ROOT/name)==digest
    entries=data[CACHE]["entries"]
    indices=[entry["index"] for entry in entries]
    assert len(indices)==len(set(indices))==21
    assert indices==data[PRODUCER]["complete_h12_source_indices"]
    assert right_q.right_charge_input(0)=={32768:-1}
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
    channels={}
    metadata=[]
    mutation=None
    for entry in entries:
        index=entry["index"]
        assert entry["formal_degree"]==data[MANIFEST]["ordered_columns"][index]["formal_degree"]
        source=formal_records(entry)
        split_num=transform(source,inverse_local,entry["radical_degree"])
        assert all(value%2==0 for value in split_num.values())
        split={mask:value//2 for mask,value in split_num.items() if value}
        numerator=transform(split,local)
        divisor=1<<(entry["formal_degree"]//2)
        intermediate=defaultdict(int)
        hits=0
        for mask,coefficient in numerator.items():
            action,state=fock.direct_term_action(mask,32768)
            if action:
                intermediate[state]-=coefficient*action
                hits+=1
                if index==13 and state==2 and mutation is None:
                    mutation=Fraction(-660*coefficient*action,divisor)
        intermediate={state:value for state,value in intermediate.items() if value}
        full_numerator=full_pbw(intermediate,pbw,pbw_inverse)
        assert all(value%divisor==0 for value in full_numerator.values())
        full={state:value//divisor for state,value in full_numerator.items()}
        producer_meta=data[PRODUCER]["channel_metadata"][len(metadata)]
        assert producer_meta["source_index"]==index
        assert (len(source),len(split),len(numerator),len(full)) == (
            producer_meta["formal_support"],producer_meta["split_support"],
            producer_meta["unit_support"],producer_meta["all_charge_full_output_support"])
        assert output_hash(full)==producer_meta["all_charge_full_output_sha256"]
        histogram=dict(Counter(str(abs(fock.charge(state))) for state in full))
        assert histogram==producer_meta["absolute_charge_histogram"]
        channels[index]=full
        metadata.append({"source_index":index,"formal_support":len(source),
                         "split_support":len(split),"unit_support":len(numerator),
                         "direct_chevalley_hits":hits,"all_output_support":len(full),
                         "delayed_division":divisor,
                         "all_output_sha256":output_hash(full),
                         "absolute_charge_histogram":histogram})
        del source,split_num,split,numerator,intermediate,full_numerator,full
        gc.collect()
    assert mutation
    for path in CANARIES:
        receipt=data[path]
        output=receipt.get("output",receipt.get("unit_input_output",[None,None])[1])
        assert output is not None and len(receipt["source_rows"])==21
        for row in receipt["source_rows"]:
            expected=row.get("raw_row_value",row.get("raw_target_value"))
            assert channels[row["index"]].get(output,0)==expected
    outputs=sorted(set().union(*(set(values) for values in channels.values())))
    assert len(outputs)==data[PRODUCER]["union_output_state_count"]
    branches={}
    for sign in ("plus","minus"):
        source_basis=[[Fraction(value) for value in col] for col in
                      data[BASIS]["branches"][sign]["remaining_full38_source_basis"]]
        coordinates=[[col[index] for col in source_basis] for index in indices]
        assert rank(coordinates,11)==9
        all_rows=[[sum(Fraction(channels[index].get(output,0))*coordinates[k][j]
                       for k,index in enumerate(indices)) for j in range(11)]
                  for output in outputs]
        assert 2 in outputs and all(x==0 for x in all_rows[outputs.index(2)])
        raw_rank=rank(all_rows,11)
        pivots=[]
        pivot_rows=[]
        for output,row in zip(outputs,all_rows):
            if rank(pivot_rows+[row],11)>len(pivot_rows):
                pivots.append(output)
                pivot_rows.append(row)
        assert raw_rank==len(pivots)
        expected=data[PRODUCER]["branches"][sign]
        assert raw_rank==expected["complete_input0_all_charge_h12_raw_rank"]
        assert pivots==expected["complete_input0_h12_pivot_outputs"]
        assert [[str(x) for x in row] for row in pivot_rows]==expected[
            "complete_input0_h12_pivot_rows_on_selected11"]
        kernel=nullspace(pivot_rows,11)
        witness=[[Fraction(value) for value in row] for row in
                 data[IMAGE]["branches"][sign]["image_witness_rows_on_selected11"]]
        old=data[OLD_FACTOR]["branches"][sign]
        weighted=[sum(Fraction(weight)*all_rows[outputs.index(state)][j]
                      for state,weight in zip(old["h12_input0_output_states"],
                                              old["primitive_integer_output_weights"]))
                  for j in range(11)]
        weighted_rank=rank([weighted],11)
        weighted_in_fhat=rank(witness+[weighted],11)==rank(witness,11)
        image_rank=rank([[sum(a*b for a,b in zip(row,vec)) for vec in kernel]
                         for row in witness],len(kernel))
        assert image_rank==expected["nonnull_fhat_rank_on_h12_raw_kernel"]
        h14_rows=[[sum(Fraction(x)*col[i] for i,x in enumerate(data[path]["full38_raw_target_row"]))
                   for col in source_basis] for path in H14_ROWS]
        joint_rank=rank(pivot_rows+h14_rows,11)
        assert joint_rank==expected["joint_with_two_h14_literal_rows_raw_rank"]
        assert len(nullspace(pivot_rows+h14_rows,11))==expected["joint_raw_kernel_dimension"]
        mutated_row=[Fraction(x) for x in all_rows[outputs.index(2)]]
        mutated_row[1]+=source_basis[1][13]*mutation
        assert mutated_row[1]
        branches[sign]={"complete_input0_raw_rank":raw_rank,
                        "complete_input0_raw_pivot_outputs":pivots,
                        "raw_kernel_dimension":len(kernel),
                        "fhat_rank_on_raw_kernel":image_rank,
                        "old_nine_output_weighted_full21_response":[str(x) for x in weighted],
                        "old_nine_output_weighted_full21_rank":weighted_rank,
                        "old_nine_output_weighted_full21_in_fhat_rowspace":weighted_in_fhat,
                        "joint_h14_two_row_rank":joint_rank,
                        "row0_to2_zero_on_all11_source_vectors":True,
                        "one_record_mutation_nonzero_on_source_column1":str(mutated_row[1])}
    report={"schema":"p06-grade10-h12-selected11-full21-input0-independent-v2",
            "passed":True,"all21_source_indices":indices,"all_output_charges_replayed":True,
            "union_output_state_count":len(outputs),"channel_replays":metadata,
            "branches":branches,
            "input_sha256":{str(path.relative_to(ROOT)):sha(path) for path in paths+
                             [ROOT/entry["path"] for entry in entries]},
            "scope":"Complete independent all21 h12 source transport from cached formal payload through filtered inverse local-pair rotor, forward unit rotor, direct Chevalley action on every unit word, right-Q input0 and full unfiltered PBW outputs. Projects all source channels onto certified selected11 in both branches, verifies four full21 physical row canaries, raw rank and one-record mutation. Ambient h11 correction quotient, global all-input upper rank unless coordinate rank attained, selector and other heights remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":
    main()
