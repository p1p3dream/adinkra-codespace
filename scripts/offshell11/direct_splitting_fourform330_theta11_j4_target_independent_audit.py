#!/usr/bin/env python3
"""Independent theta11 j4 target highest, pivot, and physical ABI audit."""
from __future__ import annotations

from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import json

import p06_grade24_h3_type768_highest_gate as spin
import direct_splitting_fourform330_d1_320_theta4_image as bridge
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PHASE=ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
OUT=BASE/'theta11_j4_target_independent_audit.json'

def sha(p):return sha256(p.read_bytes()).hexdigest()

def orient(items):
    if len(set(items))!=len(items):return 0
    return -1 if sum(items[i]>items[j] for i in range(len(items))
                 for j in range(i+1,len(items)))&1 else 1

def raise_seed(seed,root):
    out=defaultdict(int)
    for radical,active,value in seed:
        for factor,word in enumerate((radical,active)):
            for slot,old in enumerate(word):
                new=spin.spin_raise(old,root)
                if new is None:continue
                changed=word[:slot]+[new]+word[slot+1:]
                s=orient(changed)
                if not s:continue
                key=(tuple(sorted(changed)),tuple(active)) if factor==0 else (tuple(radical),tuple(sorted(changed)))
                out[key]+=s*value
    return {k:v for k,v in out.items() if v}

def mapped(radical,active,maps):
    parts=[maps[0][i] for i in radical]+[maps[1][i] for i in active]
    indices=[i for i,_ in parts]
    s=orient(indices);assert s
    z=complex(s)
    for _,factor in parts:z*=complex(*factor)
    assert z==complex(int(z.real),int(z.imag))
    return sum(1<<i for i in indices),[int(z.real),int(z.imag)]

def main():
    char_path=BASE/'theta11_j4_target_character_independent_audit.json'
    char=json.loads(char_path.read_text());assert char['passed']
    g,c,h=scalar.frame()
    phase=json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    maps=bridge.spinor_maps(g,c,phase,charge.charge_dual())
    paths=[char_path,PHASE]
    reports={}
    for typ,expected,wcopies in (('16',18,4),('128',53,2)):
        high_path=BASE/f'theta11_target_highest_fast_j4_{typ}.json'
        pair_path=BASE/f'theta11_pair_j4_{typ}.json'
        highest,pair=[json.loads(p.read_text()) for p in (high_path,pair_path)]
        assert highest['passed'] and pair['passed']
        assert highest['multiplicity']==expected==highest['weight_columns']-highest['rank']
        assert pair['paired_invariant_target_dimension']==expected*wcopies
        assert highest['exact_raising_residual']['rows']==highest['raising_rows']
        assert highest['exact_raising_residual']['kernel_vectors']==expected
        basis=highest['basis']
        checked=[]
        for copy in (0,expected-1):
            for root in range(4):
                assert not raise_seed(basis[copy],root)
                checked.append([copy,root,len(basis[copy])])
        owner={}
        for copy,seed in enumerate(basis):
            for rad,act,coef in seed:
                key=(tuple(rad),tuple(act))
                if key not in owner:owner[key]=[copy,coef,1]
                else:owner[key][2]+=1
        chosen=[];product=1
        for copy in range(expected):
            candidates=[(abs(v[1]),key,v[1]) for key,v in owner.items()
                        if v[0]==copy and v[2]==1]
            assert candidates
            _,(rad,act),coef=min(candidates)
            mask,physical_phase=mapped(rad,act,maps)
            p=pair['exterior_pivot_rows'][copy]
            assert (rad,act,coef,mask,physical_phase)==(
                tuple(p['radical']),tuple(p['active']),p['abstract_coefficient'],
                p['physical_mask'],p['physical_phase'])
            assert mask.bit_count()==11 and (mask&65535).bit_count()==4
            product*=coef;chosen.append(mask)
        assert len(set(chosen))==expected
        assert product==pair['exterior_pivot_minor_diagonal_product']
        reports[typ]={'highest_count':expected,'weight_columns':highest['weight_columns'],
                      'raising_rank':highest['rank'],'selected_seed_root_canaries':checked,
                      'physical_pivot_count':len(chosen),'pivot_product':product,
                      'paired_target_dimension':pair['paired_invariant_target_dimension'],
                      'fixed_defect_nonzero_rows':pair['nonzero_projected_rows']}
        paths.extend((high_path,pair_path))
        print(typ,expected,product,flush=True)
    receipt={'schema':'direct-splitting-fourform330-theta11-j4-target-independent-audit-v1',
             'passed':True,'types':reports,
             'total_physical_target_dimension':sum(x['paired_target_dimension'] for x in reports.values()),
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in paths},
             'scope':'B4 character complete dimensions, direct four-root raising on first/last highest seeds, exact unique physical R/J pivot for every j4 type16/128 copy and W320 paired row count. Full exact raising of all seeds and physical momentum action remain producer-bound, not independently replayed here.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))

if __name__=='__main__':main()
