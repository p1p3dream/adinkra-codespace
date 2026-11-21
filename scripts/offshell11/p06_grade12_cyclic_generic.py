#!/usr/bin/env python3
"""Exact B5-highest D5 longitudinal source to archived CUDA cyclic payload."""
from __future__ import annotations

from p06_curvature_fourform_theta28_scalar_gate import sign
from p06_grade16_aux_hook_cyclic import metric, reverse, weight
from p06_psi_gamma_traceless_highest import source_step


def to_cuda(source:dict[int,int],theta_degree:int)->tuple[dict[int,int],list[int]]:
    assert source and all(mask.bit_count()==theta_degree and weight(mask)==(2,2,2,0,0)
                          for mask in source)
    opposite={}
    for mask,value in source.items():
        factor=-1 if theta_degree*(theta_degree-1)//2 & 1 else 1
        for i in range(32):
            if mask>>i&1:factor*=sign(i)
        opposite[reverse(mask)]=factor*value
    assert len(opposite)==len(source)
    assert all(weight(mask)==(-2,-2,-2,0,0) for mask in opposite)
    assert all(not source_step(opposite,r,False) for r in range(4))
    payload={};phases=set()
    for theta_mask,value in opposite.items():
        input_mask=theta_mask^0xffffffff
        formal_mask=reverse(input_mask)
        d=formal_mask.bit_count();assert d==32-theta_degree
        bridge=-1 if (sum(i for i in range(32) if formal_mask>>i&1)+d*(d+1)//2)&1 else 1
        for i in range(32):
            if formal_mask>>i&1:bridge*=sign(i)
        adapter=-1 if (d*(d-1)//2)&1 else 1
        for i in range(32):
            if input_mask>>i&1:adapter*=metric(i if i<16 else 31-i)
        phase=bridge*adapter
        phases.add(phase)
        payload[input_mask]=phase*value
    assert len(payload)==len(source) and len(phases)==1
    return payload,sorted(phases)
