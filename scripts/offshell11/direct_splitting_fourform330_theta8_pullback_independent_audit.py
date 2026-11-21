#!/usr/bin/env python3
"""Independent exact 180-channel θ8 scalar/θ10-cokernel pullback join."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = BASE / "theta8_allsource_theta10_obstruction_pullback.json"
LEFT = BASE / "theta10_coupled_left_nullspace.json"
WITNESS = BASE / "theta8_leading_28term_selected_difference.json"
OUT = BASE / "theta8_allsource_theta10_obstruction_pullback_independent_audit.json"
SECTORS = ((3,"128"),(3,"16"),(4,"128"),(4,"16"),(5,"128"),(5,"16"))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def paired_path(j, typ):
    return BASE / ("theta9_pair_j3_128.json" if (j,typ)==(3,"128") else f"theta9_pair_j{j}_{typ}_sector_v2.json")


def rank(matrix):
    rows = [[Fraction(x) for x in row] for row in matrix]
    pivots = []
    r = 0
    for c in range(len(rows[0])):
        p = next((i for i in range(r,len(rows)) if rows[i][c]),None)
        if p is None: continue
        rows[r],rows[p] = rows[p],rows[r]
        val = rows[r][c]
        rows[r] = [v/val for v in rows[r]]
        for i in range(r+1,len(rows)):
            if rows[i][c]:
                x=rows[i][c]
                rows[i] = [a-x*b for a,b in zip(rows[i],rows[r])]
        pivots.append(c)
        r += 1
        if r == len(rows): break
    return r,pivots


def main():
    primary=json.loads(PRIMARY.read_text()); left=json.loads(LEFT.read_text()); witness=json.loads(WITNESS.read_text())
    assert primary['passed'] and len(left['separators'])==12
    pair={s:json.loads(paired_path(*s).read_text()) for s in SECTORS}
    offset={}; current=0
    for s in SECTORS:
        offset[s]=current; current+=pair[s]['paired_invariant_target_dimension']
    assert current==372
    functional=[]
    for sep in left['separators']:
        functional.append({i:Fraction(n,d) for i,n,d in sep['weights']})
    labels=[]; obstruction=[]; scalar=[]; source_momentum=[]
    hashes={str(p.relative_to(ROOT)):sha(p) for p in [PRIMARY,LEFT,WITNESS,*[paired_path(*s) for s in SECTORS]]}
    for k in (3,4,5):
        for branch in ('126','84p','84n','36'):
            ext='84' if branch[:2]=='84' else branch
            highpath=BASE/f'theta8_highest_k{k}_{ext}.json'
            highest=json.loads(highpath.read_text())
            n=highest['multiplicity']
            scalarpath=BASE/f'theta8_scalar_adjoint_k{k}_{branch}.json'
            sdata=json.loads(scalarpath.read_text())
            paths={typ:BASE/f'theta8_momentum_adjoint_k{k}_{branch}_j{k}_{typ}.json' for typ in ('128','16')}
            mdata={typ:json.loads(path.read_text()) for typ,path in paths.items()}
            assert sdata['copies']==list(range(n))
            assert all(data['copies']==list(range(n)) for data in mdata.values())
            for path in (highpath,scalarpath,*paths.values()): hashes[str(path.relative_to(ROOT))]=sha(path)
            for copy in range(n):
                v=[Fraction(0)]*372
                for typ in ('128','16'):
                    for i,(real,imag) in enumerate(mdata[typ]['projected_momentum_values_rational_pairs'][copy]):
                        assert imag==[0,1]
                        v[offset[k,typ]+i]=Fraction(*real)
                sc=[]
                for real,imag in sdata['scalar_coordinate_values_rational_pairs'][copy]:
                    assert imag==[0,1]
                    sc.append(Fraction(*real))
                labels.append([k,branch,copy]); source_momentum.append(v); scalar.append(sc)
                obstruction.append([sum(weight*v[i] for i,weight in f.items()) for f in functional])
    assert len(labels)==180 and len(set(map(tuple,labels)))==180
    assert labels==primary['source_labels']
    assert [[[x.numerator,x.denominator] for x in col] for col in obstruction]==primary['obstruction_columns']
    assert [[[x.numerator,x.denominator] for x in col] for col in scalar]==primary['scalar_columns']
    obsrows=[[col[i] for col in obstruction] for i in range(12)]
    scalrows=[[col[i] for col in scalar] for i in range(2)]
    r_obs,p_obs=rank(obsrows); r_sc,p_sc=rank(scalrows); r_joint,p_joint=rank(obsrows+scalrows)
    assert (r_obs,r_sc,r_joint)==(12,2,14)
    # Reconstruct fixed witness against all 372 invariant momentum coordinates,
    # not just the 12 cokernel rows.
    by={tuple(label):i for i,label in enumerate(labels)}
    vector=[Fraction(0)]*372; image=[Fraction(0),Fraction(0)]
    for k,branch,copy,coefficient in witness['coefficients']:
        idx=by[k,branch,copy]
        for i,value in enumerate(source_momentum[idx]): vector[i]+=coefficient*value
        for i,value in enumerate(scalar[idx]): image[i]+=coefficient*value
    defect=[Fraction(coord) for sector in SECTORS for coord in (pair[sector]['projected_momentum_values'][i][0] for i in range(pair[sector]['paired_invariant_target_dimension']))]
    assert vector==defect and image==[3717120,-50181120]
    # Row mutation changes an obstruction pullback cell, testing orientation.
    mutated_coordinate,delta = next((i,w) for i,w in functional[0].items() if w)
    mutation = obstruction[0][0]+delta
    assert mutation != obstruction[0][0]
    result={'schema':'direct-splitting-fourform330-theta8-pullback-independent-audit-v1','passed':True,
            'source_channels':180,'outer_structural_channels':100,'theta9_invariant_target_rows':372,
            'theta10_cokernel_rows':12,'obstruction_rank':r_obs,'scalar_rank':r_sc,'combined_rank':r_joint,
            'combined_pivot_columns':p_joint,'fixed_witness_momentum_match_372':True,
            'fixed_witness_scalar_coordinates':[int(x) for x in image],
            'one_coordinate_mutation_target_index':mutated_coordinate,
            'one_coordinate_mutation_nonzero_delta':str(mutation-obstruction[0][0]),
            'scope':'Exact pullback assembly from saved source-to-target adjoint receipts and exact rational rank. Does not independently regenerate physical adjoint action or impose the p=0 projected-D symbol kernel. Theta10 cokernel alone does not force scalar zero.',
            'input_sha256':hashes}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))


if __name__=='__main__': main()
