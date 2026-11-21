#!/usr/bin/env python3
"""Aggregate exact H+3 finite-field Cartan ranks and the whole-source lower bound."""
import argparse
import hashlib
import json
from pathlib import Path


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def write(path,obj):
    t=path.with_suffix('.tmp')
    t.write_text(json.dumps(obj,indent=2)+'\n')
    t.replace(path)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path)
    d=p.parse_args().directory
    pre=d/'frozen-null-g27-Cartan-rank-preflight.json'
    w0=d/'frozen-null-g27-Cartan-w0-mod257-staged.json'
    bench=d/'grade27-exact-rank-benchmark-20261119'/'benchmark.json'
    first=d/'frozen-null-g27-Cartan-gpu-first20-mod257.json'
    tail=d/'frozen-null-g27-Cartan-gpu-tail24-mod257.json'
    x=read(w0)['blocks'][0]; t=read(bench)
    v=[*t['cpu'],*t['gpu_runs']]
    assert all((a['rows'],a['columns'],a['prime'],a['rank'])==(
        x['projection_rows'],x['source_columns'],257,v[0]['rank']) for a in v)
    x={**x,'rank_lower_bound':v[0]['rank'],'packed_sha256':t['packed_input_sha256'],'gpu':t['gpu_runs']}
    y=read(first); z=read(tail)
    assert y['prime']==z['prime']==read(w0)['prime']==257
    assert y['inputs']==z['inputs']==read(w0)['inputs']
    rows=y['blocks']+z['blocks']+[x]
    f=read(pre)
    basis={tuple(k['doubled_weight']):k for k in f['dominant_weight_counts']}
    assert len(basis)==len(rows)==len({tuple(k['doubled_weight']) for k in rows})==45
    for row in rows:
        b=basis[tuple(row['doubled_weight'])]
        assert all(row[k]==b[k] for k in ('orbit','target_rows','source_columns'))
        assert 0<=row['rank_lower_bound']<=b['target_rows']
    def total(key):
        return sum(r['orbit']*r[key] for r in rows)
    rank,upper=total('rank_lower_bound'),total('target_rows')
    assert upper==f['conditioned_target_rank_ceiling']==933632
    # The preflight enumerates weights in the target. Source-only weights
    # have zero target map, and cannot increase this joint rank.
    src=total('source_columns')
    assert src<=f['actual_source_dimension']==7454720
    base=1472*256
    extra=rank-base
    cert={'schema':'11d-frozen-grade27-Cartan-H3-image-bounds-v1','prime':257,
          'scope':'Actual H+3 frame, over one 256-dimensional active column. F257 ranks lower-bound the characteristic-zero ranks. Modular deficits are not characteristic-zero upper bounds.',
          'weights_checked':len(rows),'rank_lower_bound':rank,'rank_ceiling':upper,
          'source_columns_in_target_supported_weights':src,
          'source_columns_in_zero_target_weights':f['actual_source_dimension']-src,
          'preceding_T_b_rank_exact':base,'U_rank_under_T_b_constraint_lower_bound':extra,
          'GPU_solve_event_seconds_sum':sum(r['gpu'][0]['solve_event_seconds'] for r in rows),
          'blocks':rows,'inputs':{str(g.relative_to(d)):sha(g) for g in (pre,w0,bench,first,tail)}}
    checkpoint=d/'frozen-null-g27-Cartan-H3-all45-mod257.json'
    write(checkpoint,cert)
    bp=d/'frozen-null-grade27-ordinary-rank-bounds.json'; r=read(bp)
    r['inputs']['whole_clifford_subcube4']=sha(d/'frozen-null-g27-closed-matter-subcube4-full.json')
    r['inputs']['whole_Cartan_H3']=sha(checkpoint)
    r['U_rank_at_fixed_metric_and_algebraic_matter_lower_bound']=max(
        r['U_rank_at_fixed_metric_and_algebraic_matter_lower_bound'],extra)
    cur=r['exact_metric_rank']+r['algebraic_matter_rank_at_fixed_metric']+r['U_rank_at_fixed_metric_and_algebraic_matter_lower_bound']
    r['joint_curvature_rank_bounds']['lower']=cur
    r['remaining_rank_gap']=r['joint_curvature_rank_bounds']['upper']-cur
    write(bp,r)
    print({k:v for k,v in cert.items() if k not in ('blocks','inputs')})
    print(r['joint_curvature_rank_bounds'],r['remaining_rank_gap'])


if __name__=='__main__':
    main()
