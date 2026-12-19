#!/usr/bin/env python3
"""Merge the exact normal factors in all structurally deficient grade-13 types."""

import argparse
import json
from pathlib import Path

from verify_descendant_prolongation_certificate import sha


def read(f):
    return json.loads(f.read_bytes())


def seal(root):
    paths={
        'typed':root/'typed-seal.json',
        'isolated':root/'isolated-first-normal'/'sealed.json',
        'A':root/'weighted-prefix-batch-A-complete'/'sealed.json',
        'B':root/'weighted-prefix-batch-B'/'sealed-refined.json',
        'C1':root/'weighted-prefix-GPU-10000'/'sealed.json',
        'C2C3':root/'weighted-prefix-GPU-10200-11111'/'sealed.json',
        'C4':root/'weighted-prefix-GPU-11311'/'sealed.json',
        'opposite':root/'opposite-residue-control'/'final-sealed.json',
    }
    p={k:read(x) for k,x in paths.items()}
    base={tuple(x['doubled_highest_weight']):x for x in p['typed']['tested_types']}
    assert len(base)==22 and all(x['unit_rank_exact'] for x in base.values())
    claims={}
    provenance={}
    def add(w,n,key):
        assert w in base and w not in claims, (w,key)
        assert 0<=n<=base[w]['positive_tile_rank_upper_bound']
        claims[w]=n
        provenance[w]=key
    for w,v in sorted(base.items()):
        if not v['positive_tile_rank_upper_bound']:
            assert not v['higher_source_options']
            add(w,0,'typed')
    for z in p['isolated']['types']:
        w=tuple(z['doubled_highest_weight'])
        assert z['exact_tile_rank_multiplicity']==1
        assert [q['source_grade'] for q in base[w]['higher_source_options']]==[17]
        add(w,1,'isolated')
    for k in ('A','B','C1','C2C3','C4'):
        assert p[k]['structure_sha256']==sha(paths['typed'])
        for z in p[k]['results']:
            if not z['positive_grade13_row_exact']:continue
            w=tuple(z['doubled_highest_weight'])
            inter=z['incoming_tile_intervals']
            assert set(inter)=={'17','21','25','29','33'}
            n,m=inter['17']
            assert n==m and all(inter[k]==[0,0] for k in ('21','25','29','33'))
            add(w,n,k)
    assert p['opposite']['input_sha256']['previous_prefixes']==sha(paths['B'])
    for z in p['opposite']['rows']:
        w=tuple(z['doubled_highest_weight'])
        assert z['resolved_full_grade13_row_for_type'] and z['higher_pivots_into_grade13_zero']
        add(w,z['exact_first_order_multiplicity'],'opposite')
    assert set(claims)==set(base)
    assert sum(v>0 for v in claims.values())==18
    items=[]
    for w,n in sorted(claims.items()):
        b=base[w]
        miss=b['raw_target_multiplicity']-b['unit_rank_ceiling']-n
        assert miss>=0
        items.append(dict(doubled_highest_weight=w,provenance=provenance[w],
            unit_multiplicity=b['unit_rank_ceiling'],first_order_multiplicity=n,
            higher_order_multiplicity=0,permanent_missing_multiplicity=miss,
            irrep_dimension=b['irrep_dimension']))
    def full(k):
        return 256*sum(b[k]*b['irrep_dimension'] for b in items)
    q,miss=full('first_order_multiplicity'),full('permanent_missing_multiplicity')
    assert q==1215324928 and miss==138575360
    assert q+miss==5288673*256
    return dict(schema='11d-frozen-grade13-positive-normal-structural-row-v1',
                scope='All 22 structurally deficient grade-13 types, unconditional. The complementary 134 unit sectors still require separate evidence.',
                input_sha256={k:sha(f) for k,f in paths.items()},
                structural_types=22,types_with_first_order_pivots=18,types_with_higher_order_pivots=0,
                exact_first_order_rank_in_these_types_regular_PBW=q,
                exact_permanent_deficit_in_these_types_regular_PBW=miss,
                exact_whole_grade13_positive_row_if_other_units_hit_caps=True,
                rows=items)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('root',type=Path)
    print(json.dumps(seal(a.parse_args().root),indent=2,sort_keys=True))
