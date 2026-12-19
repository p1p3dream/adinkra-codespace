#!/usr/bin/env python3
"""Exact tensor-doublet controls for the common seven-active correction."""
from collections import defaultdict
from hashlib import sha256
from itertools import product
from pathlib import Path
import json


def N(poly):
    out=defaultdict(int)
    for state,c in poly.items():
        for i,h in enumerate(state):
            if not h:
                new=state[:i]+(1,)+state[i+1:]
                out[new]+=c
    return {w:c for w,c in out.items() if c}


def complete(state,pairs):
    out=defaultdict(int)
    for choices in product((0,1),repeat=len(pairs)):
        x=list(state)
        for (hi,lo),s in zip(pairs,choices):
            assert state[hi]==1 and state[lo]==0
            if s:
                x[hi],x[lo]=0,1
        out[tuple(x)]+=(-1)**sum(choices)
    return {w:c for w,c in out.items() if c}


def panel(active_spectator):
    # Slots 0..2 lambda, 3..7 H1-negative theta, 8 H1-positive theta,
    # 9 spectator. A low theta is radical, a low lambda is radical,
    # a low spectator is active.
    state=(1,1,int(active_spectator),0,0,0,0,0,1,int(not active_spectator))
    highs=(0,1,2,8) if active_spectator else (0,1,9,8)
    pairs=tuple(zip(highs,range(3,7)))
    all_terms=complete(state,pairs)
    assert len(all_terms)==16 and all_terms[state]==1
    third=N(N(N(all_terms)))
    assert not third
    # Every term contributing to five positive radical contractions
    # must have all five negative theta low. In the one replacement
    # that exchanges a low negative with high positive theta, the new
    # low theta has the wrong compact sign.
    visible={x:c for x,c in all_terms.items() if not any(x[3:8])}
    assert visible=={state:1}
    high_theta_only_controls=[x for x in all_terms if x!=state and
        sum(not x[i] for i in range(3,9))==5]
    assert len(high_theta_only_controls)==1
    assert high_theta_only_controls[0][8]==0
    return {'spectator':'active' if active_spectator else 'radical',
            'pairs_high_low_zero_based':pairs,
            'unpaired_lows':sum(not state[i] for i in range(10) if
                i not in {z for pair in pairs for z in pair}),
            'terms':len(all_terms),'third_power_residual_support':len(third),
            'five_negative_radical_theta_visible_terms':len(visible),
            'five_radical_replacement_wrong_compact_sign':True}


def main():
    base=Path(__file__).resolve().parents[2]/'docs/11d-offshell-work/P05'
    sha=sha256((base/'p05_full32_nonminimal_metric_mixed_weight_rows-20261203.json').read_bytes()).hexdigest()
    assert sha=='6c619df22362760f6516c3a9856ef880ea543e86ec5733da075a4c02f6d7f464'
    print(json.dumps({
        'schema':'p05-full32-nonminimal-metric-seven-active-completion-v1',
        'bound_literal_torus_receipt_sha256':sha,
        'tensor_controls':[panel(True),panel(False)],
        'word_count':8*56,
        'scope':'Common one-rotation cubic correction for all seven-active/five-positive-radical words and all spectators. Not full mixed annihilator.',
    },indent=2))


if __name__=='__main__':
    main()
