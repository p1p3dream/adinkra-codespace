#!/usr/bin/env python3
"""Independent archived-PBW all-column replay of the grade14 h6 identity."""
import hashlib
import json
import random
import struct
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
from p06_grade14_h4_three_source_independent_audit import right_charge, word_action

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
PRIMARY=P06/"actual-image-curvature-fourform-grade14-h6-geometric-global-identity.json"
OUT=P06/"actual-image-curvature-fourform-grade14-h6-geometric-global-independent-audit.json"
NAMES=("q2-theta18-00010","q4-theta22-00010","q6-theta26-00010","q8-theta30-00010")
SCALES=(128,32,8,2)
COEFFS=(-1,36,-1584,192192)


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    raw=path.read_bytes();assert raw[:8]==b"P06F14O1"
    n=struct.unpack_from("<I",raw,8)[0];assert len(raw)==12+12*n
    return dict(struct.unpack_from("<Iq",raw,12+12*i) for i in range(n))


def main():
    primary=json.loads(PRIMARY.read_text());assert primary["passed"]
    combined=defaultdict(int);source_digests=[]
    for name,scale,coeff in zip(NAMES,SCALES,COEFFS):
        path=P06/f"actual-image-curvature-fourform-grade14-{name}-h6-forward-numerator.bin"
        data=load(path)
        assert all(v%scale==0 for v in data.values())
        source_digests.append(sha(path))
        for mask,value in data.items():combined[mask]+=coeff*(value//scale)
    combined={m:v for m,v in combined.items() if v}
    assert len(combined)==primary["combined_unit_terms"]==16384
    prepared=fock.terms(sorted(combined.items()))
    rng=random.Random(1406)
    pairs=[(rng.choice(list(combined.items())),rng.randrange(65536)) for _ in range(256)]
    for (mask,coefficient),state in pairs:
        direct,target=word_action(mask,state)
        fast=fock.source_action(state,fock.terms([(mask,coefficient)]))
        assert fast==({target:coefficient*direct} if direct else {})
    states,starts,sizes,offsets,matrix=fock.load_pbw()
    inverse={state:i for i,state in enumerate(states)}
    assert len(inverse)==65536
    right_nonzero=after_nonzero=maximum=0
    for inp in range(65536):
        right=right_charge(inp)
        right_nonzero+=bool(right)
        after=defaultdict(int)
        for state,coefficient in right.items():
            for out,value in fock.source_action(state,prepared).items():
                after[out]+=coefficient*value
        after={x:y for x,y in after.items() if y}
        after_nonzero+=bool(after)
        maximum=max(maximum,len(after))
        image=defaultdict(int)
        for intermediate,coefficient in after.items():
            index=inverse[intermediate]
            for j in range(sizes[index]):
                pos=starts[index]+j
                target=states[pos]
                if abs(fock.charge(target))!=6:continue
                raw=matrix[offsets[index]+j]
                assert raw%256==0
                factor=raw//256+(660 if index==pos else 0)
                if factor:image[target]+=coefficient*factor
        assert not any(image.values()),(inp,image)
        if inp%8192==8191:print("scanned",inp+1,flush=True)
    assert right_nonzero==primary["right_Q_nonzero_columns"]==49152
    assert after_nonzero==primary["after_T_nonzero_columns"]==36774
    assert maximum==primary["max_after_T_support"]==4
    # Direct selected-row mutation: q8 +1 changes the target by its audited
    # single-column value at input54817, output26898.
    q8=P06/"actual-image-curvature-fourform-grade14-q8-theta30-00010-h6-forward-numerator.bin"
    q8_unit={m:v//2 for m,v in load(q8).items()}
    after=defaultdict(int)
    for state,coefficient in right_charge(54817).items():
        for out,value in fock.source_action(state,fock.terms(sorted(q8_unit.items()))).items():
            after[out]+=coefficient*value
    target=26898
    mutation=0
    for intermediate,coefficient in after.items():
        index=inverse[intermediate]
        for j in range(sizes[index]):
            pos=starts[index]+j
            if states[pos]!=target:continue
            raw=matrix[offsets[index]+j]
            mutation+=coefficient*(raw//256+(660 if index==pos else 0))
    assert mutation==-10560
    receipt={"schema":"p06-grade14-h6-geometric-global-independent-audit-v1",
             "passed":True,"primary_sha256":sha(PRIMARY),
             "source_sha256":dict(zip(NAMES,source_digests)),
             "all_unit_input_columns":65536,"right_Q_nonzero_columns":right_nonzero,
             "after_T_nonzero_columns":after_nonzero,"max_after_T_support":maximum,
             "Fhat_T_rightQ_nonzero_columns":0,"literal_word_canaries":len(pairs),
             "q8_mutation_value":mutation,
             "scope":"Independent all-column PBW left-Fhat replay with literal Clifford-word canaries and direct q8 mutation. This is only the h6 target identity for one geometric four-source combination, not a source-map or selector identity."}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":main()
