#!/usr/bin/env python3
"""Independent recursive Clifford check of the four-radical wedge action."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
from p06_grade16_h5_n4_early_hit import radial_w4

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
OUT=BASE/'actual-image-selector-n4-radial-wedge-independent-audit.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def recursive_w4(quad,state):
    out=defaultdict(int)
    for pos,generator in enumerate(quad):
        other=quad[:pos]+quad[pos+1:]
        for mid,value in cd.radial_w3(*other,state).items():
            step,target=cd.prime_act(generator,mid)
            if step:out[target]+=(-1 if pos%2 else 1)*step*value
    assert all(z%4==0 for z in out.values())
    return {k:z//4 for k,z in out.items() if z}


def main():
    states=tuple(range(256))
    checks=0
    nonzero=0
    first=None
    for quad in itertools.combinations(range(16),4):
        for state in states:
            direct=dict(radial_w4(quad,state))
            recursive=recursive_w4(quad,state)
            assert direct==recursive,(quad,state,direct,recursive)
            checks+=1
            nonzero+=bool(direct)
            if direct and first is None:
                first={'quad':list(quad),'state':state,'output':sorted(direct.items())}
    assert checks==1820*256 and nonzero>0 and first
    result={'schema':'p06-selector-n4-radial-wedge-independent-audit-v1','passed':True,
            'all_quadruples':1820,'radial_states_per_quadruple':len(states),
            'exact_recursive_vs_24_permutation_checks':checks,
            'sorted_quadruple_antisymmetrizer_checks':checks,'nonzero_actions':nonzero,
            'first_nonzero_control':first,
            'scope':'Direct 4! Clifford antisymmetrization on every sorted quadruple and every 256 radial state used by the N4 raw row is independently equal to the recursive one-generator action on archived W3, with exact 1/4 normalization.',
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (cd.JOIN,)}}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),checks,nonzero)


if __name__=='__main__':main()
