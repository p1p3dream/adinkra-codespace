#!/usr/bin/env python3
"""Pin an immutable prefix of a live prime-power run for exact replays."""

import argparse
import os
from pathlib import Path

from run_frozen_flat_top_leading import load, put, sh


def run(live, out, digits):
    assert live.resolve()!=out.resolve()
    out.mkdir(parents=True,exist_ok=True)
    c=load(live/'prime-power-status.json')
    assert 1<=digits<=c['digits_verified']
    steps=c['digits'][:digits]
    assert [q['digit'] for q in steps]==list(range(1,digits+1))
    for q in steps:
        name=f"digit-{q['digit']:04d}.npy"
        a,b=live/name,out/name
        assert sh(a)==q['digit_sha256']
        if not b.exists(): os.link(a,b)
        assert a.samefile(b) or sh(b)==q['digit_sha256']
    u=out/'prime-power-status.json'
    tmp=out/f'.status-{os.getpid()}.tmp'
    put(tmp,{**c,'digits_verified':digits,'digits':steps,
        'modulus_bits':(c['prime']**digits).bit_length()})
    os.replace(tmp,u)
    print(u,sh(u),flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('live',type=Path)
    a.add_argument('out',type=Path)
    a.add_argument('digits',type=int)
    run(**vars(a.parse_args()))
