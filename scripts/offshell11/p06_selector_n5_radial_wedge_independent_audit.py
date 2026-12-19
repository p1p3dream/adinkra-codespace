#!/usr/bin/env python3
"""Exact recursive versus direct antisymmetrized radial W5 controls."""
import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

from p06_selector_n6_radial_wedge_independent_audit import wedge
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
OUT=P06/"actual-image-selector-n5-radial-wedge-independent-audit.json"


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def direct(word,state):
    out=defaultdict(int)
    for perm in itertools.permutations(word):
        sign=-1 if sum(perm[i]>perm[j] for i in range(5) for j in range(i+1,5))&1 else 1
        target=state;coefficient=sign
        for g in reversed(perm):
            step,target=split.prime_act(g,target)
            coefficient*=step
            if not coefficient:break
        if coefficient:out[target]+=coefficient
    assert all(v%120==0 for v in out.values())
    return {k:v//120 for k,v in out.items() if v}


def main():
    words=list(itertools.combinations(range(16),5))
    assert len(words)==4368
    chosen=[words[i] for i in (0,1,15,63,127,255,511,1023,2047,3000,4367)]
    chosen += [(0,1,2,14,15),(0,2,4,11,15),(1,3,5,10,14)]
    chosen=tuple(dict.fromkeys(tuple(sorted(w)) for w in chosen))
    checks=nonzero=paired=0
    for word in chosen:
        paired+=any(a+b==15 for a,b in itertools.combinations(word,2))
        for state in range(256):
            expected=direct(word,state)
            assert dict(wedge(word,state))==expected
            checks+=1;nonzero+=bool(expected)
    assert checks==len(chosen)*256 and nonzero and paired
    receipt={"schema":"p06-selector-n5-radial-wedge-independent-audit-v1",
             "passed":True,"all_words":4368,"sampled_words":[list(w) for w in chosen],
             "checks":checks,"nonzero_actions":nonzero,"metric_paired_words":paired,
             "scope":"Recursive normalized W5 equals direct 120-permutation antisymmetrization on all256 radial states for deterministic words including complementary metric pairs. No selector inference.",
             "input_sha256":{str(Path(split.__file__).relative_to(ROOT)):sha(Path(split.__file__))}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":main()
