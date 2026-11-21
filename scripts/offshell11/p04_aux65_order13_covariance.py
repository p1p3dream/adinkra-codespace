#!/usr/bin/env python3
"""Missing hook65 Y-order-13 Lorentz covariance and complete Hom coverage."""
from __future__ import annotations
import hashlib,json,random
from itertools import combinations
from pathlib import Path
from verify_p04_first_slice_rank import rref
import p04_aux65_variance_canary as canary
import p04_aux65_composition_screen as comp
ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_p04_aux65_composition_20261031/variance_canary.json'
COMP=ROOT/'results/direct_splitting_p04_aux65_composition_20261031/receipt.json'
OUT=ROOT/'results/direct_splitting_p04_aux65_composition_20261031/order13_covariance.json'
STANDALONE=ROOT/'results/direct_splitting_p04_aux65_composition_20261031/order13_standalone.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    old=json.loads(BASE.read_text())
    prior_full=old['passed'] and old['checks']['Y_full_J01']==32*66*11*6
    d=json.loads(COMP.read_text());minor=[w['values'] for w in d['return_clifford_order_minor_rows']]
    old_orders=(0,1,2,5,10,23);new_orders=old_orders+(13,)
    old_rank=len(rref([[row[i] for i in old_orders] for row in minor],len(old_orders))[1])
    new_rank=len(rref([[row[i] for i in new_orders] for row in minor],len(new_orders))[1])
    assert (old_rank,new_rank)==(2,3)==(old_rank,d['return_hom_dimension'])
    order=comp.ORDERS[13];rng=random.Random(65132026)
    checks={'all55_samples':0,'J01_full':0};bad=None
    for a,b in combinations(range(11),2):
      for _ in range(8):
        alpha=rng.randrange(32);pair=comp.PAIRS[rng.randrange(66)];p=rng.randrange(11)
        e=canary.check_y(a,b,order,alpha,pair,p);checks['all55_samples']+=1
        if e and bad is None:bad=('sample',e)
    for alpha in range(32):
      for pair in comp.PAIRS:
        for p in range(11):
          e=canary.check_y(0,1,order,alpha,pair,p);checks['J01_full']+=1
          if e and bad is None:bad=('full',e)
    result={'passed':bad is None,'first_bad':str(bad)[:1000] if bad else None,
            'order_index':13,'order':order,'checks':checks,
            'previous_six_order_minor_rank':old_rank,'combined_seven_order_minor_rank':new_rank,
            'complete_return_Hom_dimension':d['return_hom_dimension'],
            'previous_six_order_full_J01_complete':prior_full,
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (BASE,COMP,ROOT/'scripts/offshell11/p04_aux65_variance_canary.py')},
            'scope':'Incremental exact order13 Y canary plus previous six-order full J01 receipt; combined orders span full 3D return Hom. Source X full J01 covered by previous receipt.'}
    (OUT if prior_full else STANDALONE).write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(result['passed'],checks,new_rank,result['first_bad'])
if __name__=='__main__':main()
