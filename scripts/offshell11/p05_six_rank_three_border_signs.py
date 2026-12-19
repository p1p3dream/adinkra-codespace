"""Intersect rank-three bordered Schur inertias with one shared c=0 allocation."""
import argparse
import json
from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path
from p05_doublet_carrier_spin4_returns import read


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args()
    signed,rh=read('p05_doublet_carrier_spin4_complement_signed_joint-20261202.json',
        '0b191f5ae13610f83c46e561c3ec6c0e47d01a409eb9d686ed2e8e25ed06dcd4')
    joint,mh=read('p05_doublet_carrier_spin4_complement_signed_joint_allocations-20261202.json',signed['filtered_allocations_sha256'])
    alloc=joint['rosters'][0]
    m=alloc['roster_multiplicities']
    assert m==[21,9,19,4,9,7,4]
    report=[]
    for p in range(4):
        n=3-p; counts=Counter();states=[set(),set()]
        for v,minp,minn in alloc['allocations_with_min_H33_indices']:
            if not (minp<=p<=v[5] and minn<=n<=m[5]-v[5]):continue
            good=[set(),set()]
            for s in range(3):
                for a in range(5-2*s):
                    for b in range(5-2*s-a):
                        pos=9+s+a-3*p; neg=5+s+b-3*n
                        for side,i in enumerate((1,4)):
                            if 0<=pos<=v[i] and 0<=neg<=m[i]-v[i]:
                                good[side].add((s,a,b))
            if not all(good):continue
            for g,seen in zip(good,states):seen.update(g)
            for ss in product(*[{s for s,a,b in g} for g in good]):counts[ss]+=1
        report.append(dict(positive=p,negative=n,counts_by_mismatch_pair={str(k):v for k,v in sorted(counts.items())},
                           possible_local_states=[sorted(t) for t in states]))
    obj=dict(signed_receipt_sha256=rh,source_allocation_sha256=mh,
        state_order='s=rank(graph mismatch), a,b=positive and negative indices of core restricted to ker L',
        inertia_formula='16-square: (9+s+a-3p,5+s+b-3n); 2s+a+b<=4',
        counts_are='distinct shared allocations per ordered mismatch pair, necessary not sufficient',results=report)
    blob=(json.dumps(obj,indent=2)+'\n').encode();args.out.write_bytes(blob)
    for r in report: print(r['positive'],r['negative'],r['counts_by_mismatch_pair'])
    print(sha256(blob).hexdigest())


if __name__=='__main__':
    main()
