#!/usr/bin/env python3
"""Seal full rank of the ordinary three-packet null metric map."""
import argparse
from collections import defaultdict
import hashlib
import json
from math import comb
from pathlib import Path

from run_g27_cartan_stonkbot import publish


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('staged','rank_receipt','output'):
        p.add_argument(key,type=Path)
    a=p.parse_args()
    source=json.loads(a.staged.read_bytes())
    result=json.loads(a.rank_receipt.read_bytes())
    g=source['source_total_grade']
    assert g in (25,27)
    assert source['prime']==result['prime'] and source['inputs']==result['inputs']
    keys=lambda row:tuple(row['doubled_weight'])
    staged={keys(q):q for q in source['blocks']}
    solved={keys(q):q for q in result['blocks']}
    assert len(staged)==len(solved)==len(source['blocks'])==len(result['blocks'])
    assert staged.keys()==solved.keys()
    blocks=defaultdict(list)
    for key,s in solved.items():
        t=staged[key]
        assert s['residue_matrix_sha256']==t['residue_matrix_sha256']
        assert s['rank_lower_bound']==t['target_rows']==s['projection_rows']
        boost,b,grade,k=key
        assert 0<=b<16 and grade==g and k==0
        blocks[boost].append(s)
    assert set(blocks)=={-3,-1,1}
    ranks={}
    for boost,n in ((-3,1),(-1,9),(1,45)):
        values=blocks[boost]
        formal=sum(q['rank_lower_bound'] for q in values)
        k=16-(g-boost)//2-1
        assert formal==n*comb(16,k)
        ranks[str(boost)]={'formal_rank':formal,'out_radical_degree':16-k,'blocks':len(values)}
    actual=sum(z['formal_rank'] for z in ranks.values())*256
    out={'schema':'11d-frozen-full-null-metric-triangular-exact-v1','source_grade':g,
         'exact_joint_metric_curvature_rank':actual,'actual_minimal_clifford_dim':256,
         'prime':result['prime'],'independent_packet_ranks':ranks,
         'input_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                         for p in (a.staged,a.rank_receipt)},
         'proof':'Literal boost support is triangular; full row rank modulo the prime in all radical matrices gives full rank over characteristic zero. In each diagonal packet the operator is one radical multiplication, with only invertible Fock parity on the active coefficient.'}
    publish(a.output,out)
    print(actual,ranks)


if __name__=='__main__':
    main()
