#!/usr/bin/env python3
"""Screen the final dual on certified compact blocks and the known genuine span."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
from tarfile import open as taropen
import gzip
import json
import numpy as np

from p05_full32_metric_d9_final_normalized_dual import A,DOC,P,Q,L,CARRY101,context,sha
from p05_full32_metric_d9_panel92_95_weyl_roster import J
from p05_full32_metric_d9_top_offset_regression import FAILED

COMPACT='1782d31e0be0ddd070aea634272bc17b0107340740739f2196b5ad658d22cb7f'
LITERAL_IDS=[('weyl','41111',0,1),('weyl','42200',0,1)]


def rank(G):
    return Q.B.minor(np.asarray(G,dtype=np.int64))['rank']


def label(k):
    return ''.join(map(str,k['highest']))


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('two_bands',type=Path)
    x=ap.parse_args()
    pair=A.load(x.two_bands)
    assert pair['all_pairs_zero'] and pair['genuine_new_columns']==11
    assert pair['retained_raw_101']==CARRY101 and pair['retained_unit_101']==4160
    p=DOC/'p05_full32_metric_d9_materialized_100_weyl_roster-20261203.json'
    _,y,rows,_,top,piv,_,R,E,U,T,_,W,C,r=context(p,100)
    assert (L@r%P).tolist()==pair['target']
    S=np.column_stack((-L@C,L@W))%P
    assert S.shape==(2,104) and rank(S)==2
    c=DOC/'p05_full32_metric_d9_compact_full_chart-20261203-ledger.json.gz'
    cert=DOC/'p05_full32_metric_d9_compact_full_chart-20261203.json'
    payload=DOC/'p05_full32_metric_d9_compact_full_chart-20261203-input.tgz'
    assert sha(c)==COMPACT
    q=json.loads(gzip.decompress(c.read_bytes()))
    b=A.load(cert)
    assert b['coordinate_ledger']==COMPACT and b['unit']==47371
    M=np.array(q['square_mod_prime'],dtype=np.int64)
    Mi=np.array(q['inverse_mod_prime'],dtype=np.int64)
    assert M.shape==(104,104) and J.determinant(M,P)==47371 and np.array_equal(M@Mi%P,np.eye(104,dtype=np.int64))
    with taropen(payload) as tar:
        rr=tar.extractfile('./receipt.json').read()
        assert sha256(rr).hexdigest()==b['basis_input']
    rr=json.loads(rr)
    sample=np.array(rr['cols_mod_prime'],dtype=np.int64).T
    F=sample[q['coordinate_row_ids'],:]
    assert F.shape==(104,111) and np.array_equal(F[:,q['column_indices']],M)
    assert q['compact_columns']==[rr['columns'][j] for j in q['column_indices']]
    K=S@M%P
    Ka=S@F%P
    assert rank(K)==rank(Ka)==2
    target=S@y%P
    assert target.tolist()==pair['target']==[51509,25820]
    tco=Mi@y%P
    assert np.array_equal(K@tco%P,target)
    f=DOC/'p05_full32_metric_d9_materialized_104_two_functionals-20261204.json'
    assert sha(f)==FAILED
    a=A.load(f)
    C0=np.block([[U,U@T%P],[R,E]])
    cols={}
    for g in a['groups']:
        if not g['ids'] or tuple(g['ids'][0]) not in LITERAL_IDS:continue
        k,=map(tuple,g['ids'])
        p0={z['row']:z['values'][0] for z in g['entries']}
        p0.update({i:z for i,l,z in g['archived_lower_cells'] if tuple(l)==k})
        assert set(p0)==set(range(104))
        cols[k]=np.array([p0[i] for i in range(104)],dtype=np.int64)
    G=np.column_stack((C0,*[cols[k] for k in LITERAL_IDS]))
    assert G.shape==(104,102) and not (S@G%P).any()
    D=Mi@G%P
    assert np.array_equal(M@D%P,G)
    gr=rank(D)
    assert gr==102
    selected_102_rows=[*range(101),102]
    unit102=J.determinant(G[selected_102_rows,:],P)
    assert unit102
    ids=top+piv+LITERAL_IDS
    std=defaultdict(list); all0=defaultdict(list)
    for j,k in enumerate(q['compact_columns']):std[label(k)].append(j)
    for j,k in enumerate(rr['columns']):all0[label(k)].append(j)
    logs=[]
    parts={}
    for h,I in sorted(std.items()):
        B=all0[h]
        sub=F[:,B]
        z=Ka[:,B]
        p0=K[:,I]
        g=rank(sub)
        nz=rank(z)
        d0=rank(p0)
        D0=D[I]
        w=p0@D0%P
        assert not np.any(w) or d0>0
        parts[h]=w
        logs.append(dict(highest=h,certified_basis_columns=len(I),all_archived_columns=len(B),
                         full_archived_block_dimension=g,block_paired_rank=nz,
                         basis_slice_paired_rank=d0,known_pure_block_dimension=g-nz,
                         known_genuine_projection_to_basis_block_rank=rank(D0),
                         partial_paired_contribution_rank=rank(w),
                         literal_block_paired_rows=[dict(id=rr['columns'][ci],value=Ka[:,ci].tolist()) for ci in B],
                         compact_target_contribution=(p0@tco[I]%P).tolist()))
    assert not (np.sum(list(parts.values()),axis=0)%P).any()
    cc=Q.B.minor(K)['cols']
    global_unit=J.determinant(K[:,cc],P)
    assert global_unit
    cw=Q.T.inverse(K[:,cc])@target%P
    assert np.array_equal(K[:,cc]@cw%P,target)
    ctrl=[]
    with taropen(payload) as tar:
        for j,v in zip(cc,cw,strict=True):
            id0=q['compact_columns'][j]
            lab=label(id0)
            block=next(t for t in rr['blocks'] if ''.join(map(str,t['h']))==lab)
            f0=tar.extractfile(f'./{lab}-highest.json.gz').read()
            assert sha256(f0).hexdigest()==block['highest_sha256']
            high=json.loads(gzip.decompress(f0))
            assert high['E'][id0['left']] and high['R'][id0['right']]
            assert block['E']['unit'] and block['R']['unit']
            ctrl.append(dict(id=id0,basis_column=j,value=K[:,j].tolist(),
                             highest_archive=block['highest_sha256'],
                             highest_units=[block['E']['unit'],block['R']['unit']],
                             native_norm_inverse=block['right'][id0['right']]['norm_inverse'],
                             quotient_target_coefficient=int(v)))
    mixj=next(j for j in range(G.shape[1]) if any(w[:,j].any() for w in parts.values()))
    cancel={h:w[:,mixj].tolist() for h,w in parts.items() if w[:,mixj].any()}
    assert len(cancel)>=2 and not (np.sum(list(cancel.values()),axis=0)%P).any()
    print(json.dumps(dict(schema='p05-final-compact-normalized-dual-structural-screen-v1',prime=P,
                          two_bands=sha(x.two_bands),preserved_natural101=CARRY101,
                          basis=COMPACT,complete_readout_dimension=104,unit=47371,
                          normalized_compact_controls=ctrl,quotient_rank=2,control_minor=global_unit,
                          genuine_known_rank=gr,known_genuine_full_quotient=[[0]*102]*2,
                          known_genuine_unit_102=unit102,known_genuine_102_rows=selected_102_rows,
                          columns_known_genuine=ids,block_reports=logs,closure_of_known_sources='mod-prime span equals the kernel of the two functionals',
                          cancellation_control={'genuine_id':ids[mixj],'nonzero_block_parts':cancel},
                          target=target.tolist(),untouched_selected_crosses=400,
                          missing_map='Exact evaluation of still unmaterialized allowed Lorentz-filtered basis restrictions, followed by the two surviving quotient rows. Compact unrestricted controls are not genuine generators.',
                          modulo_only=True),
                     sort_keys=True,indent=2))


if __name__=='__main__':
    main()
