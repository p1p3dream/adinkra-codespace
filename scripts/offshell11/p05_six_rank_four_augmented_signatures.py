"""Apply augmented inertia on both tensors to the same archived c=0 spectator allocation."""
import itertools
import json
from p05_doublet_carrier_spin4_returns import read


def main():
    gate,h=read('p05_doublet_carrier_rank4_augmented_pair_no-20261202.json',
                'e14ba7c971727954674809069358b467b5707db56472c9f68577c4ed37511e15')
    for name,digest in gate['sources'].items():
        read(name,digest)
    signed,sh=read('p05_doublet_carrier_spin4_complement_signed_joint-20261202.json')
    data,dh=read('p05_doublet_carrier_spin4_complement_signed_joint_allocations-20261202.json',
                 signed['filtered_allocations_sha256'])
    assert data['type_order']==[[1,1],[1,3],[2,2],[2,4],[3,1],[3,3],[4,2]]
    roster=next(x for x in data['rosters'] if x['c']==0)
    assert roster['roster_multiplicities']==[21,9,19,4,9,7,4]
    def allowed(p,n,s):
        out=set()
        for a,b in itertools.product(range(8),repeat=2):
            if 2*s+a+b>7: continue
            pos,neg=9-3*p+s+a,5-3*n+s+b
            if min(pos,neg)<0: continue
            # The full tensor contains the square and a fixed negative evaluation.
            for cap in range(10):
                if pos<=cap and max(1,neg)<=9-cap: out.add(cap)
        return out
    cases=[]
    for p in range(5):
        n=4-p
        rows=[v for v,lo,ln in roster['allocations_with_min_H33_indices']
              if lo<=p<=v[5] and ln<=n<=7-v[5]]
        ranks={}
        for l,r in gate['remaining_augmented_rank_pairs']:
            a,b=allowed(p,n,l),allowed(p,n,r)
            keep=[v for v in rows if v[1] in a and v[4] in b]
            ranks[f'{l},{r}']=dict(count=len(keep),positive_tensor_caps=sorted({(v[1],v[4]) for v in keep}))
        cases.append(dict(signature=[p,n],prior_count=len(rows),pre_augmented_min_positive=[
            min(v[i] for v in rows) for i in (1,4)] if rows else None,pairs=ranks))
    assert [d['signature'] for d in cases if any(x['count'] for x in d['pairs'].values())]==[[2,2],[3,1]]
    assert cases[4]['prior_count']==4032 and cases[4]['pre_augmented_min_positive']==[2,2]
    print(json.dumps(dict(augmented_receipt=h,signed_receipt=sh,allocations_sha256=dh,cases=cases),indent=2))


if __name__=='__main__': main()
