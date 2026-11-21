#!/usr/bin/env python3
"""Authenticate the small-channel release calculations against their operands."""
import argparse
from hashlib import sha256
import json
from pathlib import Path


def load(p):
    return json.loads(p.read_text())


def sha(f):
    return sha256(f.read_bytes()).hexdigest()


def checks(root,p,key,expected,variant='candidate'):
    m=load(root/'stage.json')
    g=load(root/'gpu.json')
    assert m['prime']==p and len(m['jobs'])==len(g)
    rank=cols=0
    for j,r in zip(m['jobs'],g,strict=True):
        if 'operand' in j:
            assert sha(root/j['operand'])==j.get('sha256',j.get('operand_sha256'))
        out=j['columns' if variant=='columns' else 'candidates']
        assert (r['prime'],r['rows'],r['columns'])==(p,j['rows'],out)
        assert 0<=r['rank']<=min(j['rows'],out)
        rank+=j['orbit']*r['rank']
        cols+=j['orbit']*out
    assert cols-rank==expected,(key,cols,rank,expected)
    return dict(stage_sha256=sha(root/'stage.json'),gpu_sha256=sha(root/'gpu.json'),
                candidate_columns=cols,rank=rank,nullity=expected)


def seal(root,proof,out):
    R={}
    E=root/'relax-r0-exact'
    F=load(E/'exact-witnesses.json')
    assert F['three_form_combination']==[5,1,2]
    assert F['exact_payload_sha256']==sha(E/'exact-witnesses.npz')
    assert F['wt_spectrum_allowed']==[12,32] and F['new_lift_projection_nonzero']==10560
    for p in (257,509):
        f=E/f'integrability-column-layout-{p}.json'
        r=load(f)
        assert (r['prime'],r['rows'],r['columns'],r['rank'])==(p,5984,352,352)
        z0=root/(f'relax-r0-{p}' if p==257 else 'relax-r0-509-correct')
        z={'S0_quadratic':checks(z0,p,'S0',4313),
            'S0_integrability':dict(rank=352,receipt_sha256=sha(f),operand_sha256=sha(E/f'integrability-{p}.u16c'))}
        for d in (3,4):
            z[f'S0_exterior_after_p_annihilates_degree_{d}']=checks(
                root/f'relax-r0-exterior-{p}/degree-{d}',p,'S0 origin',0,'columns')
        for rel,dim1,dim2 in [('r1',1728,1638),('r01',1760,2200)]:
            a=root/f'relax-{rel}-{p}/exterior-cubic'
            assert load(a/'stage.json')['exterior_degree_two_dim']==dim2
            z[rel]=checks(a,p,rel,0)
            z[rel]['central_generator_upper_bound']=330+dim1+dim2
        R[str(p)]=z
    out.write_text(json.dumps(dict(
        schema='11d-selected-small-Clifford-channel-release-receipt-v1',
        exact_degree_two_lifts=166,exact_S0_origin_length=198,
        split_prime_replays=R,exact_witness_manifest_sha256=sha(E/'exact-witnesses.json'),
        proof_sha256=sha(proof),generic_clifford_simple_dimension=65536,
        scope='Companion evidence: changing only the two small relation channels cannot open a nonnull curvature response in this presentation.'),
        sort_keys=True,indent=2)+'\n')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('root','proof','out'):a.add_argument(k,type=Path)
    seal(**vars(a.parse_args()))
