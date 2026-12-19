#!/usr/bin/env python3
"""Bind the 104 targets without recomputing the sealed source prefix."""
from argparse import ArgumentParser
import gzip
from pathlib import Path
import json

import numpy as np

import p05_full32_metric_d9_momentum_block_audit as A
from p05_full32_metric_d9_genuine_chart_batch import CHART, Q

P, W, D = Q.P, A.W, Q.DOC
RAW_SEAL = '6f931acbb98a6a99d8dfe4a46eea11722f8bbeb7d2c22860c4b373f2522e3d6f'
OLD = (
    ('f6933c5a1630f55db6744257d9e0db066aae0595a1ee15937b0ac1207bf647b7',
     '/tmp/p05-d9-momentum-block-133153-nz/receipt.json'),
    ('1a949d66d89680a13f9633a3b783b3df6ac50a46a6d319df3d000555d7f9da93',
     '/tmp/p05-d9-momentum-block-133153-rhs/receipt.json'),
    ('96d7dd93c56efea32b08a9a28aa12f952e231cd13903f27299d1fe9056b04921',
     '/tmp/p05-d9-unrestricted-panel-135945/receipt.json'),
)
DEN = 3448023220224000


def bind_rows(items):
    out={}
    for item in items:
        w=tuple(item['quotient_word'])
        assert w not in out and w[6:] in A.PAIRS
        assert len(item['raw'])==2
        v=A.gg(item['value'])
        for j,mu,z in zip((16,18),(W.ONE,W.neg(W.II)),item['raw'],strict=True):
            k=tuple(sorted((*w,j)))
            assert list(k)==z['raw_word'] and (-1)**k.index(j)==z['insertion_sign']
            assert z['theta5_sign']==-(-1)**k.index(5)
            assert len(z['prescribed_Y9_terms'])==6
            y=A.add(map(A.gg,z['prescribed_Y9_terms']))
            assert y==A.gg(z['prescribed_Y9'])
            e=A.add((A.gg(z['C10_cubic_hook']),A.gg(z['C10_vector']),W.neg(y)))
            assert e==A.gg(z['defect'])
            assert W.sm(z['insertion_sign'],W.mul(mu,e))==v
        out[w]=item['value']
    return out


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('fresh',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--old-directory',type=Path,
                   help='read the three imports as prefix-0.json through prefix-2.json here')
    u=p.parse_args()
    g=D/'p05_full32_metric_d9_compact_full_chart-20261203-ledger.json.gz'
    assert W.digest(g)==CHART
    ledger=json.loads(gzip.decompress(g.read_bytes()))
    spec=ledger['coordinate_rows']
    c=D/'p05_full32_metric_closed_source-20261203.json'
    h=D/'p05_full32_metric_b8_curvature_pilot-20261203.json'
    assert W.digest(c)==RAW_SEAL
    s=A.load(c); piv=A.load(h)
    chart=s['chart']['literal_target_candidate_residual_old_raw_scale']
    s0=pow(DEN,-1,P)
    target=[]
    _,C=A.literal_clifford()
    a={16:W.ONE,18:W.II}
    assert [int(C[20,j]) for j in range(32)]==[int(j==5) for j in range(32)]
    assert np.array_equal(C.T,-C)
    for i,(raw,diag,residual) in enumerate(chart):
        assert raw==(diag+residual)%P
        assert piv['corrected_residual_in_natural_row_order'][i]==20*residual%P
        w,j,v=spec[i]['chart']
        w=(*w,j+16)
        spectator = a if v is None else {v+16:W.ONE}
        cofactors=[]
        for v,c0 in spectator.items():
            for k,j in enumerate(w):
                coef=-(-1)**k*int(C[v,j])
                if coef:
                    cofactors.append(dict(word=w[:k]+w[k+1:],gaussian_multiplier=W.sm(coef,c0)))
        assert spec[i]['old_index']==i
        target.append(dict(i=i,coordinate=spec[i],exact_expression={
            'cofactors':cofactors,'basis':'(5 F_B - 16 F_E)/(5*D), D=3448023220224000'},
            archived_raw_target=raw,archived_raw_diagonal=diag,archived_raw_residual=residual,
            raw_source_mod_prime=raw*s0%P,
            metric_source_mod_prime=raw*s0*(-pow(16,-1,P))%P))
        if not cofactors:
            assert raw==0
            target[-1].update(raw_source_gaussian=['0','0'],provenance='empty top exterior contraction')
    # Seed separation saved two exact diagonal values and its off-diagonal
    # target difference, all in scale 20*DEN. Restore the same diagonal.
    seed=D/'p05_full32_metric_b8_corrected_seed_image-20261203.json'
    assert W.digest(seed)=='bf3b750bd2251a21b9d501756b4156e1d92c0f6c9e3f227abbe40baaca0a659e'
    sr=A.load(seed)
    assert sr['exact_gaussian_separating_rows']==[0,1,7]
    for k,(i,row) in enumerate(zip((0,1,7),sr['exact_gaussian_pivot_and_probe_entries'],strict=True)):
        from fractions import Fraction
        n=tuple(map(Fraction,row[1]))
        if k==2:
            x,y=sr['exact_gaussian_separating_coefficients'][2]
            u0,v0=sr['exact_gaussian_separation_on_r']
            n=W.add(n,(Fraction(u0*x+v0*y,x*x+y*y),Fraction(v0*x-u0*y,x*x+y*y)))
        val=list(map(str,(t/(20*DEN) for t in n)))
        assert A.residue(val)==target[i]['raw_source_mod_prime']
        target[i].update(raw_source_gaussian=val,provenance='exact two-seed import with diagonal restored')
    cached={}; inputs=[]
    for idx,(sha,path) in enumerate(OLD):
        a0=u.old_directory/f'prefix-{idx}.json' if u.old_directory else Path(path)
        assert W.digest(a0)==sha
        rec=A.load(a0)
        read=bind_rows(rec['rows'])
        inputs.append(sha)
        for word,v in read.items():cached[word]=(v,idx)
    s=A.load(u.fresh)
    extra=bind_rows(s['rows'])
    assert s['fixed_chart']
    assert list(extra)==[tuple(r['word']) for r in spec[52:] if 5 in r['word']]
    for i,r in enumerate(spec[42:],42):
        w=tuple(r['word'])
        if 5 not in w:
            val,prov=['0','0'],'Theta(e20)=theta5 factor'
            assert i in ledger['exact_target_structural_zero_coordinates']
            if w in cached:
                assert cached[w][0]==val
        elif i<52:
            val,k=cached[w]
            prov=f'import:{k}'
        else:
            val=extra[w]
            prov='fresh: two independently inserted reads; mu=1 and -i'
        target.append(dict(i=i,coordinate=r,raw_source_gaussian=val,provenance=prov,
                           raw_source_mod_prime=A.residue(val),
                           metric_source_mod_prime=A.residue(val)*(-pow(16,-1,P))%P))
    assert len(target)==104
    assert [r['i'] for r in target if r.get('provenance','').startswith('Theta')]==ledger['exact_target_structural_zero_coordinates']
    out=dict(schema='p05-104-target-assembly-v1',chart_sha256=CHART,top_source_sha256=RAW_SEAL,
             sealed_top_square_sha256=W.digest(h),momentum_prefix_receipts=inputs,
             new_25_receipt=W.digest(u.fresh),raw_target='unrescaled finite comparison on raw metric Euler input',
             metric_factor='-1/16 on the whole 104-vector, not on matrix columns',
             top_representation='25 numeric Gaussian coordinates; 17 exact coefficient circuits with imported residues',
             exact_top_seed_sha256=W.digest(seed),
             top_path_data=dict(paths=A.load(c)['paths'], weights=['1/3448023220224000','-1/1077507256320000'],
                 definition='F_B/F_E are integer Gaussian path cofactors of the two signed-divisor paths; read alternating subset recurrence with a=e16+i e18 and unit starting component y=4 times transverse trace; signed divisors are already in the weights'),
             old_prefix_read_again=False,new_reads=25,new_structural_zeros=27,targets=target)
    u.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
