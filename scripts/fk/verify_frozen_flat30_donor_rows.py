#!/usr/bin/env python3
"""Read all literal word/form row labels and the prescribed donor independently."""
import argparse
from pathlib import Path
import numpy as np
from run_frozen_flat_top_leading import load, put, sh


def run(template,anchor,out):
    f=template/'band-stage.json';d=load(f);a=load(anchor/'layout.json')
    assert d['anchor_sha256']==sh(anchor/'layout.json')
    assert a['layout_sha256']==sh(anchor/'flat-top-layout.npz')
    z=template/'operands.npz';assert d['output_sha256'][z.name]==sh(z)
    with np.load(z) as u,np.load(anchor/'flat-top-layout.npz') as c:
        order=sorted(d['A3'],key=lambda k:int(k[1:]),reverse=True)
        assert all(d['A3'][k]==len(c[k]) for k in order)
        rows=np.concatenate([c[k] for k in order])
        rhs=np.concatenate([c['rhs_'+k] if 'rhs_'+k in c else np.zeros((len(c[k]),2),dtype=np.int64) for k in order])
        assert np.array_equal(u['rows'],rows) and np.array_equal(rhs,u['rhs'])
        fm=u['forms'];rs=u['A3_by_word'];good=u['A3_by_word_valid']
        w=np.fromfile(template/'A3-words.u32',dtype='<u4')
        assert len(w)==len(rs)==len(good)
        words=np.broadcast_to(w[:,None],good.shape)[good]
        fields,labels=rs[good].T
        assert np.array_equal(np.sort(labels),np.arange(len(rows)))
        assert np.array_equal(rows[labels],np.column_stack((words,fm[fields])))
    put(out,dict(literal_stage_sha256=sh(f),anchor_sha256=sh(anchor/'layout.json'),
        all_rows_and_donor_values_match=True,rows_checked=len(rows),
        nonzero_prescribed_rows=int(np.count_nonzero(np.any(rhs,axis=1)))))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('template','anchor','out'):p.add_argument(k,type=Path)
    run(**vars(p.parse_args()))
