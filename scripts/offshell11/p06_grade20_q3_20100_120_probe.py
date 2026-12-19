#!/usr/bin/env python3
"""Bounded root-descendant probe for the theta26 20100 longitudinal120 line."""

import json
import struct
from collections import defaultdict
from pathlib import Path

from p06_psi_gamma_traceless_highest import WEIGHTS,source_step

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
SEED=BASE/'actual-image-curvature-fourform-grade20-q3-20100-theta26-highest.bin'

def add(a,b,sign=1):
    out=defaultdict(int)
    for k,v in a.items():out[k]+=v
    for k,v in b.items():out[k]+=sign*v
    return {k:v for k,v in out.items() if v}

def root_action(state,root,raising=False):return source_step(state,root,raising)

def bracket(a,b):return lambda x:add(a(b(x)),b(a(x)),-1)

def e1_action(raising=False):
    actions=[lambda x,i=i:root_action(x,i,raising) for i in range(5)]
    action=actions[4]
    for i in (3,2,1,0):action=bracket(actions[i],action)
    return action

def d5_highest(state):
    if any(root_action(state,i,True) for i in range(4)):return False
    e4=lambda x:root_action(x,3,True)
    e5=lambda x:root_action(x,4,True)
    composite=add(add(e5(e5(e4(state))),e5(e4(e5(state))),-2),e4(e5(e5(state))))
    return not composite

def main():
    blob=SEED.read_bytes();assert blob[:8]==b'P06G3HW1'
    count=struct.unpack_from('<I',blob,8)[0]
    seed=dict(struct.unpack_from('<Iq',blob,12+12*i) for i in range(count))
    lower=e1_action(False)
    one=lower(seed);two=lower(one)
    for name,state in [('one',one),('two',two)]:
        weights={tuple(sum(WEIGHTS[i][a] for i in range(32) if mask>>i&1) for a in range(5)) for mask in state}
        print(name,'terms',len(state),'max',max(map(abs,state.values()),default=0),'weights',weights,'D5highest',d5_highest(state))

if __name__=='__main__':main()
