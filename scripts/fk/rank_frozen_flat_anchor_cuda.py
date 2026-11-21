#!/usr/bin/env python3
"""Run exact CUDA ranks for a signed flat-anchor root indicator."""

import argparse
import json
from pathlib import Path
import subprocess

from run_frozen_flat_top_leading import load,put,sh


def run(anchor,rank):
    layout=anchor/'layout.json'
    A=load(layout)
    result={}
    for case in A['leading_source_anchor_cases']:
        name=case['name']; q=anchor/case['coo']
        assert case['sha256']==sh(q)
        m,n,k=(case[f] for f in ('rows','columns','independent_Hom_dimension'))
        args=[str(rank.resolve()),str(m),str(n),str(q), '1']
        z=json.loads(subprocess.check_output(args))
        assert [z[f] for f in ('prime','rows','columns','rank')]==[257,m,n,n-k]
        z.update(input_sha256=sh(q),rank_binary_sha256=sh(rank))
        put(anchor/(name+'.rank.json'),z)
        result[name]=z
        print(name,'exact rank lower bound',n-k,'of',n,flush=True)
    put(anchor/'gpu.json',dict(layout_sha256=sh(layout),results=result))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('anchor',type=Path)
    p.add_argument('rank',type=Path)
    run(**vars(p.parse_args()))
