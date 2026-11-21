#!/usr/bin/env python3
"""Sparse two-prime rank and exact highest replay of physical84 N1 lines."""
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts/offshell11'))
import p06_selector_n1_84_all10_total768_highest as producer
import p06_selector_n1_128_live_coupling_independent_audit as rank_api

BASE=ROOT/'docs/11d-offshell-work/P06'
INPUT=BASE/'actual-image-selector-n1-84-all10-total768-highest.json'
OUT=BASE/'actual-image-selector-n1-84-all10-highest-independent-audit.json'

def main():
    original=json.loads(INPUT.read_text());output=[]
    left=list(itertools.combinations(range(9),3))
    for item in original['entries']:
        kind=item['right_type']
        right=(list(itertools.combinations(range(9),3)) if kind=='84'
               else list(itertools.combinations_with_replacement(range(9),2)))
        columns=[(l,r,s) for l in left for r in range(16) for s in right
                 if producer.weight(l,r,s)==producer.TARGET]
        assert len(columns)==item['weight_columns']
        rows=defaultdict(dict)
        for col,key in enumerate(columns):
            for root in range(4):
                for target,value in producer.raise_one(key,root,kind).items():
                    rows[('raise',root,target)][col]=value
            if kind=='44':
                trace=producer.pair_api.metric_trace(key[2])
                if trace:rows[('trace',key[0],key[1])][col]=trace
        matrix=[{row:values.get(i,0) for row,values in rows.items() if values.get(i,0)}
                for i in range(len(columns))]
        ranks={str(p):rank_api.rank_sparse(matrix,p) for p in (2147483647,2147483629)}
        assert all(rank==item['rank'] for rank in ranks.values())
        for seed in item['highest_seeds']:
            state={(tuple(r['left_threeform']),r['radical_spinor'],tuple(r['right_vectors'])):r['coefficient']
                   for r in seed}
            assert len(state)==len(seed)
            for root in range(4):
                raised=defaultdict(int)
                for key,value in state.items():
                    for target,coefficient in producer.raise_one(key,root,kind).items():
                        raised[target]+=value*coefficient
                assert not any(raised.values())
            if kind=='44':
                traces=defaultdict(int)
                for (l,r,s),value in state.items():traces[(l,r)]+=value*producer.pair_api.metric_trace(s)
                assert not any(traces.values())
        output.append({'right_type':kind,'weight_columns':len(columns),'rows':len(rows),
                       'modular_ranks':ranks,'exact_highest_lines':len(item['highest_seeds']),
                       'seed_supports':item['seed_supports']})
    result={'schema':'p06-selector-n1-84-all10-highest-independent-audit-v1',
            'passed':True,'producer_sha256':hashlib.sha256(INPUT.read_bytes()).hexdigest(),
            'entries':output,
            'scope':'Independent sparse rank at two primes and exact raising/right44 trace replay using archived representation actions. Does not test physical adapter, C_sigma null lattice, Fhat, or selector.'}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(hashlib.sha256(OUT.read_bytes()).hexdigest(),[(x['right_type'],x['modular_ranks']) for x in output])

if __name__=='__main__':main()
