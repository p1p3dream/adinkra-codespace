#!/usr/bin/env python3
"""Replay the 15-row compact reduction, exact target and genuine 51-row margin."""
from argparse import ArgumentParser
from pathlib import Path
import gzip
import json

import numpy as np

import p05_full32_metric_d9_compact_pair as K
import p05_full32_metric_d9_momentum_orbit_cartan as C
import p05_full32_metric_d9_momentum_orbit_join as J

O,A,W=C.O,C.A,C.W
D=O.D
P=J.P
DEFS={
    9:((1,-1,0),(2,0,-1),(8,0,1)),
    10:((3,0,-1),(1,-1,0),(8,0,1)),
    11:((3,1,0),(1,0,-2),(2,1,0),(8,-1,0)),
    13:((4,-1,0),(5,0,-1),(12,0,1)),
    14:((4,1,0),(5,0,1),(12,0,1)),
}
PIV=list(range(9))+[12]


def target(path,words):
    q=A.load(path)
    assert len(q['rows'])==7
    vals=[]
    for obj,word in zip(q['rows'],words,strict=True):
        assert tuple(obj['quotient_word'])==word
        val=A.gg(obj['value'])
        assert val!=W.ZERO
        for u,s,row in zip((16,18),(W.ONE,W.neg(W.II)),obj['raw'],strict=True):
            w=tuple(sorted((*word,u)))
            assert tuple(row['raw_word'])==w and row['theta5_sign']==-(-1)**w.index(5)
            y=A.add(A.gg(x) for x in row['prescribed_Y9_terms'])
            e=A.add((A.gg(row['C10_cubic_hook']),A.gg(row['C10_vector']),W.neg(y)))
            assert y==A.gg(row['prescribed_Y9']) and e==A.gg(row['defect'])
            assert W.sm((-1)**w.index(u),W.mul(s,e))==val
        vals.append(val)
    return vals


def main():
    a=ArgumentParser(description=__doc__)
    a.add_argument('compact',type=Path)
    a.add_argument('source',type=Path)
    a.add_argument('gauge',type=Path)
    z=a.parse_args()
    p=A.load(z.compact)
    words=list(map(tuple,p['words']))
    assert len(words)==15 and p['source_information_used'] is False
    assert sorted(p['modular_row_pivots']['rows'])==PIV and p['compact_character_width']==128
    M=np.array(p['certified_column_values'],dtype=np.int64).T
    q=p['modular_row_pivots']
    det=J.determinant(M[np.ix_(q['rows'],q['cols'])],P)
    assert det==64502==q['determinant']
    r=C.evaluator()
    v=[r(w) for w in words]
    old_left=[r(tuple(range(6))+pair) for pair in ((24,29),(24,31),(26,29))]
    old_d2={}
    for d,c in zip(old_left,((0,-2),(1,0),(1,0)),strict=True):
        for s,x in d.items():W.push(old_d2,s,W.mul(c,x))
    path=D/'p05_full32_metric_d9_momentum_d2_stabilizer-20261203.json'
    assert W.digest(path)==O.D2_SHA and len(old_d2)==144
    for j,eq in DEFS.items():
        assert not np.any((M[j]-sum(A.residue((u,w))*M[i] for i,u,w in eq))%P)
        d=v[j].copy()
        for i,x,y in eq:
            for k,b in v[i].items():W.push(d,k,W.neg(W.mul((x,y),b)))
        if j==14:assert d=={k:W.mul((0,-1),b) for k,b in old_d2.items()}
        else:assert not d

    before=A.load(D/'p05_full32_metric_d9_momentum_block-20261203.json')
    assert W.digest(D/'p05_full32_metric_d9_momentum_block-20261203.json')==O.BLOCK_SHA
    rhs=[A.gg(before['rhs_read'][k]) for k in J.ROW_IDS]+[W.ZERO,W.ZERO]+target(z.source,words[8:])
    for k,eq in DEFS.items():
        assert rhs[k]==A.add(W.mul((x,y),rhs[j]) for j,x,y in eq)
    b=A.load(z.gauge)
    assert b['compact']==W.digest(z.compact) and b['old_unit']==47199
    m=b['schur']
    assert m['rank']==1 and m['rows']==[0] and m['determinant']==10797
    joint=47199*10797%P
    assert joint
    atlas=D/'p05_full32_metric_d9_momentum_orbits-20261203-atlas.json.gz'
    assert W.digest(atlas)=='ec04795719fe89d6cfc2c70ca1023a2956cdb527d7d36f5749783d44afc8c752'
    orb=next(x for x in json.loads(gzip.decompress(atlas.read_bytes()))['blocks'] if x['representative']==list(words[8][:6]))
    signed={tuple(v['pair']):v['rows'] for v in orb['orbits'] if v['labels']=='unjoined'}
    assert set(signed)=={w[6:] for w in words[8:]}
    gained=sum(signed[words[i][6:]] for i in (8,9,10,11))
    assert gained==24
    print(json.dumps(dict(schema='p05-d9-compact-panel-exact-rank-v1',
                paired_widths=K.dims(),compact_rank=10,compact_minor=det,
                independent_input_pivots=PIV,dependent_source_exact_pass=sorted(DEFS),
                source_values=[[str(x),str(y)] for x,y in rhs[8:]],
                compact_path=W.digest(z.compact),source_path=W.digest(z.source),
                genuine_rank_lower=51,genuine_joint_unit=joint,
                genuine_closed_new_representatives=[8,9,10,11],
                genuine_unresolved_new_representatives=[12,13,14],
                new_compatible_literal_rows=gained,
                unjoined_after={'orbits':4632-4,'literal_rows':90957-gained},
                genuine_input_path=W.digest(z.gauge),
                genuine_no_go=False),indent=2,sort_keys=True))


if __name__=='__main__':
    main()
