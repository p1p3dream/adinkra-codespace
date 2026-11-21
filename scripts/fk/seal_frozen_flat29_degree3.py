#!/usr/bin/env python3
"""Audit a degree-three quadratic field comparison and any exact rank-gap proof."""

import argparse
from collections import Counter
from pathlib import Path

import numpy as np

from check_frozen_flat29_vector_cutoff import exterior_characters
from count_frozen_Maxwell_top_packet import SPIN, VECTOR, tensor
from count_frozen_physical_anchor_packets import donor
from run_frozen_flat_top_leading import load, put, sh
from seal_frozen_flat29_degree2_obstruction import pivot_minor


def determinant(a, p):
    a = np.asarray(a, dtype=np.int64).copy()
    det = 1
    for j in range(len(a)):
        active = np.flatnonzero(a[j:, j])
        if not active.size:
            return 0
        k = j + int(active[0])
        if k != j:
            a[[j, k], j:] = a[[k, j], j:]
            det = -det
        z = int(a[j, j])
        det = det*z % p
        use = np.flatnonzero(a[j+1:, j]) + j+1
        scale = (a[use, j]*pow(z, -1, p)) % p
        a[use, j+1:] = (a[use, j+1:]-scale[:, None]*a[j, j+1:]) % p
    return det % p


def run(anchor, signed, field, classification, gauge_seal, cutoff_seal=None, inventory=None):
    A, B = (load(d/'layout.json') for d in (anchor, signed))
    C = load(classification)
    degree=C['PBW_degree']
    assert degree in (28,29)
    expected=(( [5,5,5,1,1],128128,[21,23],279543,509964,944) if degree==29 else
              ( [6,6,6,0,0],182182,[20,22],352798,621944,408))
    highest, dim, minima, rows, full_rows, width=expected
    assert A['highest_weight']==B['highest_weight']==highest
    assert A['donor_dimension']==B['donor_dimension']==C['strict_quadratic_dimension']==dim
    assert A['classification_sha256']==B['classification_sha256']==sh(classification)
    assert [A['maximum_source_momentum_degree'], B['minimum_source_momentum_degree'],
            B['maximum_source_momentum_degree']] == [2,3,3]
    earlier = load(anchor/'exact-leading-sources.json')
    assert sh(anchor/'exact-leading-sources.npz') == earlier['source_sha256']
    assert sh(anchor/'layout.json') == earlier['layout_sha256']
    result = load(field/'field-result.json')
    assert result['signed_layout_sha256'] == sh(signed/'layout.json')
    assert result['anchor_sha256'] == sh(anchor/'layout.json')
    assert result['fit_minima']==minima
    if inventory is not None:
        assert A['inventory_sha256']==B['inventory_sha256']==sh(inventory)
        w,=load(inventory)['packets']
        assert w['doubled_generator_highest_weight']==highest
        eligible={(g['exterior_degree'],f['field']=='scale'):
                  (g['open_pair_coordinates'],g['hom_dimension']) for f in w['carriers']
                  for g in f['grades'] if g['momentum_degree']<=3 and g['hom_dimension']}
        assert eligible=={(z['exterior_degree'],z['scalar']):
                          (z['columns'],z['independent_Hom_dimension']) for d in (A,B)
                          for z in d['leading_source_anchor_cases']}
    for v in B['leading_source_anchor_cases']:
        name = v['name']
        assert sh(signed/v['signed_coo']) == v['signed_sha256']
        rec = load(field/(name+'.basis.json'))
        assert rec['stage257_sha256'] == v['sha256']
        assert rec['prime'] == result['prime']
        assert rec['basis_sha256'] == sh(field/(name+'.basis.bin'))
        assert rec['nonzero_original_residuals'] == 0
        # A unit rank minor for the root map matching its independent
        # characteristic-zero rank allows its full kernel to specialize.
        sketch = load(field/(name+'.sketch.json'))
        peel = load(field/(name+'.peel.json'))
        assert rec['basis_columns'] == v['independent_Hom_dimension']
        assert (sketch['rank_lower_bound']+peel['sparse_rank'] ==
                v['columns']-v['independent_Hom_dimension'])
    gauge = load(gauge_seal)
    assert gauge['all_residuals_zero'] and gauge['ordinary_vector_parameters'] == 11
    wt=tuple(highest)
    chars=exterior_characters(SPIN,36-degree)
    g=[donor(tensor(chars[32-degree+2*d],Counter(VECTOR)),d).get(wt,0) for d in range(3)]
    assert g==([0,4,30] if degree==29 else [0,1,8])
    if cutoff_seal is not None:
        K=load(cutoff_seal)
        assert K['pbw_degree']==degree and K['highest_weight']==highest
        assert K['gauge_parameter_multiplicities'][:3]==g
        assert K['exact_vector_image_dimensions_from_cutoff_one'][2]==sum(g)
    n = earlier['exact_basis_size'] + sum(v['independent_Hom_dimension']
                                        for v in B['leading_source_anchor_cases'])
    assert n==width
    upper = n-sum(g)
    fit = field/'fit'
    f = load(fit/'band-stage.json')
    d = load(fit/'band-device.json')
    dense = load(fit/'dense-inputs.json')
    for key,label,k in (('A3','A',minima[0]),('metric','Metric',minima[1])):
        assert f[key]=={t:u for t,u in A['target_row_sizes'].items()
                        if t.startswith(label) and int(t.removeprefix(label))>=k}
    assert sh(fit/'band-stage.json') == d['input_sha256']
    assert sh(field/'merged-source.npz') == f['source_sha256']
    assert [dense['columns'], dense['rows'], dense['prime']] == [n,rows,result['prime']]
    assert dense['source_row_sha256'] == d['output_sha256']
    p, m = dense['prime'], dense['rows']
    for name, width, rank in (('coeff',n,result['fit_rank']),
                               ('augmented',n+1,result['fit_augmented_rank'])):
        q = load(fit/(name+'-rank.json'))
        assert [q[k] for k in ('rows','columns','rank','prime')] == [m,width,rank,p]
        assert sh(fit/(name+'.u16c')) == dense['files'][name+'.u16c']
    c, e = result['fit_rank'], result['fit_augmented_rank']
    assert c <= upper and c <= e <= c+1
    out = dict(schema=f'11d-flat-pbw{degree}-degree3-audit-v1', prime=p, embedding=d['imag'],
               source_dimension=n, literal_rows=m, gauge_multiplicities=g,
               coefficient_upper_bound=upper, coefficient_field_rank=c, augmented_field_rank=e,
               characteristic_zero_exclusion=False, input_sha256={
                   'signed_layout':sh(signed/'layout.json'), 'classification':sh(classification),
                   'gauge':sh(gauge_seal), 'result':sh(field/'field-result.json'),
                   'dense':sh(fit/'dense-inputs.json'),
                   'exact_vector_cutoff':sh(cutoff_seal) if cutoff_seal else None,
                   'independent_source_inventory':sh(inventory) if inventory else None})
    if result['verified_full_layout']:
        full=field/'full'
        f0=load(full/'band-stage.json'); d0=load(full/'band-device.json')
        assert f0['complete_literal_layout'] and f0['anchor_sha256']==sh(anchor/'layout.json')
        assert result['full_device_sha256']==sh(full/'band-device.json')
        assert d0['input_sha256']==sh(full/'band-stage.json')
        assert d0['prime']==p and d0['imag']==d['imag']
        z=full/f'band-mod{p}.npz'
        assert d0['output_sha256']==sh(z)
        L=anchor/'flat-top-layout.npz'
        assert A['layout_sha256']==sh(L)
        with np.load(z) as got,np.load(L) as labels:
            a3,metric=got['A3'],got['metric']
            af=sorted((k for k in labels.files if k.startswith('A') and k[1:].isdigit()),
                      key=lambda k:int(k[1:]),reverse=True)
            mf=[k for k in labels.files if k.startswith('Metric') and k[6:].isdigit()]
            assert f0['A3']=={k:len(labels[k]) for k in af}
            assert f0['metric']=={k:len(labels[k]) for k in mf}
            expected=np.concatenate([labels['rhs_'+k] if 'rhs_'+k in labels.files else
                                     np.zeros((len(labels[k]),2),dtype=np.int64) for k in af])
            wanted=(expected[:,0]+d['imag']*expected[:,1])%p
            assert a3.shape==(A['A3_rows'],1) and metric.shape==(A['metric_rows'],1)
            assert np.any(wanted) and np.array_equal(a3[:,0],wanted) and not np.any(metric)
        assert result['full_literal_rows']==len(a3)+len(metric)==full_rows
        out.update(full_literal_rows_verified=result['full_literal_rows'],
                   independent_full_literal_replay=True,
                   full_output_sha256=sh(z))
    if c == upper and e == c+1:
        aug = np.memmap(fit/'augmented.u16c',mode='r',dtype='<u2',shape=(n+1,m)).T
        co = np.memmap(fit/'coeff.u16c',mode='r',dtype='<u2',shape=(n,m)).T
        for j in range(0,n,16):
            k=min(j+16,n)
            assert np.array_equal(co[:,j:k],aug[:,j:k])
        rhs = np.flatnonzero(aug[:,-1])
        assert rhs.size
        rng = np.random.default_rng(182945)
        for size in (6144,24576,98304,m):
            take = np.unique(np.r_[rhs,rng.choice(m,size,replace=False)]).astype(np.int32)
            rows, cols = pivot_minor(aug, take, p)
            if len(cols) == e:
                break
        assert len(cols) == e and cols[-1] == n
        minor = aug[np.ix_(rows,cols)].astype('<u2')
        det = determinant(minor,p)
        assert det
        path = field/'augmented-minor.u16'
        minor.tofile(path)
        out.update(characteristic_zero_exclusion=True, characteristic_zero_rank=c,
                   characteristic_zero_augmented_rank=e, minor=dict(
                       rows=rows.tolist(),columns=cols,determinant=det,sha256=sh(path)))
    put(field/'audited-degree3.json',out)
    print(field/'audited-degree3.json')


if __name__ == '__main__':
    a = argparse.ArgumentParser(description=__doc__)
    for k in ('anchor','signed','field','classification','gauge_seal'):
        a.add_argument(k,type=Path)
    a.add_argument('--cutoff-seal',type=Path)
    a.add_argument('--inventory',type=Path)
    run(**vars(a.parse_args()))
