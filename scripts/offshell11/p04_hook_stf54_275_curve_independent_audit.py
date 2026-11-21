#!/usr/bin/env python3
"""Independent all-charge replay of the typed 275 momentum-curve controls."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

from p04_aux_mixed_y_gauge_gate import ETA
from p04_new_fermion1408_hook_fixed_rank import projected_hook_basis
from p04_hook_stf54_275_compensator_independent_audit import (
    add, compensator_return, old_return,
)

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
PRIMARY = BASE / "hook_stf54_275_curve_covariance.json"
BOOST = BASE / "hook_stf54_275_compensator_independent_audit.json"
OUT = BASE / "hook_stf54_275_curve_independent_audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def symmetric_entries(h):
    out=[]
    for (i,j),value in h.items():
        out.append((i,j,value))
        if i!=j:out.append((j,i,value))
    return out


def source(p,entries,raise_vector=True):
    out={}
    for i,j,value in entries:
        for c,pc in p.items():
            coefficient=value*pc*ETA[c]*(ETA[i] if raise_vector else 1)
            out=add(out,projected_hook_basis(i,c,j),coefficient)
    return out


def main():
    primary=json.loads(PRIMARY.read_text())
    boost=json.loads(BOOST.read_text())
    assert primary['passed'] and boost['passed']
    cases=[
        ('timelike_e0',{0:1},{(1,2):1}),
        ('spacelike_e2',{2:1},{(1,3):1}),
        ('boost_transverse',{0:5,1:4},{(2,3):1}),
        ('boost_mixed',{0:5,1:4},{(0,2):4,(1,2):-5}),
        ('boost_diagonal',{0:5,1:4},{(0,0):16,(0,1):-20,(1,1):25,(2,2):-9}),
        ('null_mixed',{0:1,1:1},{(0,2):1,(1,2):-1}),
        ('null_longitudinal',{0:1,1:1},{(0,0):1,(0,1):-1,(1,1):1}),
    ]
    reports=[]
    wrong_source=False
    wrong_return=False
    for name,p,h in cases:
        entries=symmetric_entries(h)
        s=sum(ETA[i]*v*v for i,v in p.items())
        assert sum(ETA[i]*v for i,j,v in entries if i==j)==0
        for j in range(11):
            assert sum(p.get(i,0)*v for i,k,v in entries if k==j)==0
        hook=source(p,entries)
        momentum=tuple(p.get(i,0) for i in range(11))
        nonzero=0
        for alpha in range(32):
            old=old_return(hook,alpha,momentum)
            new=compensator_return([(i,j,v*ETA[i]*ETA[j]) for i,j,v in entries],alpha,s)
            assert not np.any(old+5040*new),(name,alpha)
            nonzero+=int(np.count_nonzero(old))
            if name=='boost_mixed' and alpha==0:
                bad_source=old_return(source(p,entries,False),alpha,momentum)
                wrong_source=bool(np.any(bad_source+5040*new))
                bad_return=compensator_return(entries,alpha,s)
                wrong_return=bool(np.any(old+5040*bad_return))
        reports.append({'case':name,'p_squared':s,'source_hook_terms':len(hook),
                        'nonzero_old_return_cells':nonzero,'zero_cells':32*352})
    assert reports==primary['cases']
    assert wrong_source and wrong_return
    receipt={
        'schema':'p04-hook-stf54-275-curve-independent-audit-v1',
        'passed':True,
        'primary_curve_sha256':sha(PRIMARY),
        'independent_boost_plane_sha256':sha(BOOST),
        'cases':reports,
        'all_78848_old_fermion_cells_zero':True,
        'wrong_vector_raise_detected':wrong_source,
        'wrong_return_metric_detected':wrong_return,
        'scope':'Separate source/index assembly using the audited direct-gamma return primitive. It replays seven typed p,h controls including spacelike, mixed and null cases, all32 charges, with two metric mutations. The full boost-plane polynomial identity is separately bound. No full 275 Q action or off-shell closure is inferred.',
    }
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),len(reports))


if __name__=='__main__':main()
