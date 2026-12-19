#!/usr/bin/env python3
"""Certify an exact null-shell cutoff obstruction from a literal rank gap."""

import argparse
from pathlib import Path

import numpy as np

from run_frozen_flat_top_leading import load,put,sh
from seal_frozen_flat29_degree2_obstruction import determinant,pivot_minor


def run(classification,anchor,gauges,literal,out):
    A=load(anchor/'layout.json'); C=load(classification); K=load(gauges)
    assert A['classification_sha256']==sh(classification)
    assert C['complete_target_classification'] and C['PBW_degree']==K['pbw_degree']
    assert A['highest_weight']==K['highest_weight']
    cases=[r for r in C['decomposition'] if r['highest_weight']==A['highest_weight']]
    t,=cases
    assert t['strict_multiplicity']==1 and t['irrep_dimension']==A['donor_dimension']
    d=A['maximum_source_momentum_degree']
    assert A['minimum_source_momentum_degree']==0
    x=load(anchor/'exact-leading-sources.json'); g=load(anchor/'gpu.json')
    assert x['layout_sha256']==g['layout_sha256']==sh(anchor/'layout.json')
    assert x['source_sha256']==sh(anchor/'exact-leading-sources.npz')
    assert x['gpu_sha256']==sh(anchor/'gpu.json')
    n=x['exact_basis_size']
    assert n==A['source_anchor_width']
    k=K['exact_vector_image_dimensions_from_cutoff_one'][d-1]
    upper=n-k
    h=load(literal/'band-stage.json')
    f=load(literal/'band-device.json')
    a=load(literal/'dense-inputs.json')
    assert h['anchor_sha256']==sh(anchor/'layout.json') and h['source_sha256']==x['source_sha256']
    assert f['input_sha256']==sh(literal/'band-stage.json') and a['source_row_sha256']==f['output_sha256']
    for s,kind in (('A3','A'),('metric','Metric')):
        lo=min(v['exterior_degree']-((2 if v['scalar'] else 3) if s=='A3' else
                (0 if v['scalar'] else 1)) for v in A['leading_source_anchor_cases'])
        want={l:m for l,m in A['target_row_sizes'].items()
              if l.startswith(kind) and int(l.removeprefix(kind))>=lo}
        assert h[s]==want
    p=a['prime'];m=a['rows']
    assert p==257 and n==a['columns']
    assert m==sum(h['A3'].values())+sum(h['metric'].values())
    for mode,width,want in (('coeff',n,upper),('augmented',n+1,upper+1)):
        L=load(literal/(mode+'-rank.json'))
        assert [L[s] for s in ('prime','rows','columns','rank')]==[p,m,width,want]
        f0=literal/(mode+'.u16c')
        assert sh(f0)==a['files'][f0.name]
    co=np.memmap(literal/'coeff.u16c',mode='r',dtype='<u2',shape=(n,m)).T
    aug=np.memmap(literal/'augmented.u16c',mode='r',dtype='<u2',shape=(n+1,m)).T
    assert np.array_equal(co,aug[:,:n]) and aug.max()<p
    rhs=np.flatnonzero(aug[:,-1]);assert len(rhs)
    rng=np.random.default_rng(728628)
    for width in (4096,16384,m):
        take=np.unique(np.r_[rhs,rng.choice(m,min(width,m),replace=False)]).astype(np.int32)
        rows,cols=pivot_minor(aug,take,p)
        if len(cols)==upper+1:break
    assert len(cols)==len(rows)==upper+1 and cols[-1]==n
    det=determinant(aug[np.ix_(rows,cols)],p)
    assert det
    put(out,dict(schema=f"frozen-flat-pbw{C['PBW_degree']}-exact-cutoff-obstruction-v1",
        PBW_degree=C['PBW_degree'],source_momentum_degree_cutoff=d,
        source_covariant_columns=n,ordinary_vector_kernel_dimension=k,
        characteristic_zero_coefficient_rank=upper,characteristic_zero_augmented_rank=upper+1,
        excluded_target_irrep_dimension=A['donor_dimension'],literal_rows=m,
        characteristic_zero_exclusion=True,
        independent_augmented_minor=dict(prime=p,imag=f['imag'],rows=rows.tolist(),columns=cols,determinant=det),
        input_sha256=dict(classification=sh(classification),anchor=sh(anchor/'layout.json'),
            exact_source=x['source_sha256'],gauge_cutoff=sh(gauges),dense=sh(literal/'dense-inputs.json'),
            stage=sh(literal/'band-stage.json'),device=sh(literal/'band-device.json')),
        scope='Exact exclusion of a normalized lift in this source momentum cutoff only.'))
    print('rank',upper,'to',upper+1,'across',m,'rows; independent determinant',det,flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('classification','anchor','gauges','literal','out'):a.add_argument(k,type=Path)
    run(**vars(a.parse_args()))
