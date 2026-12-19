#!/usr/bin/env python3
"""Seal the finite degree checks for the full polynomial right presentation."""
import argparse
from hashlib import sha256
import json
from pathlib import Path


def sha(p):
    return sha256(p.read_bytes()).hexdigest()


def load(f):
    return json.loads(f.read_text())


def ranks(root,p):
    st=load(root/'stage.json')
    assert st['prime']==p
    assert st['trace_rank']==352 and st['trace_kernel']==st['wedge_square_injection']==1408
    assert st['candidate_dimension']==45056 and st['bracket_vector_rank']==11
    assert st['binary_sha256']==sha(root/'batch.bin')
    f, *rr=map(int,(root/'rank.txt').read_text().split())
    assert f==p and len(rr)==len(st['jobs'])==15
    values={}
    for j,r in zip(st['jobs'],rr,strict=True):
        assert 0<=r<=min(j['candidates'],j['rows'])
        assert j['sha256']==sha(root/j['operand'])
        values[tuple(j['weight'])]=[r,j['candidates'],j['orbit']]
    assert sum(r*o for r,n,o in values.values())==40909
    assert sum((n-r)*o for r,n,o in values.values())==4147
    tests={}
    for name,njobs,sz,rank in [('exterior-cubic',9,36608,36608),('full-cubic',11,132704,122464)]:
        br=root/name; bs=load(br/'stage.json')
        assert bs['prime']==p and bs['fixture_sha256']==st['fixture_sha256']
        gg=load(br/'gpu.json')
        assert len(gg)==len(bs['jobs'])==njobs
        if name=='exterior-cubic':assert bs['binary_sha256']==sha(br/'batch.bin')
        total=assigned=0
        for j,g in zip(bs['jobs'],gg,strict=True):
            assert j['sha256']==sha(br/j['operand'])
            assert (g['prime'],g['rows'],g['columns'])==(p,j['rows'],j['candidates'])
            assert 0<=g['rank']<=min(g['rows'],g['columns'])
            total+=j['orbit']*g['rank']
            assigned+=j['orbit']*g['columns']
        assert (total,assigned)==(rank,sz)
        tests[name]=dict(rank=rank,dimension=sz,kernel=sz-rank,
                        stage_sha256=sha(br/'stage.json'),gpu_sha256=sha(br/'gpu.json'))
    for name,unconstrained in [('degree-four',False),('degree-four-no-q',True)]:
        br=root/name; st4=load(br/'stage.json'); gd=load(br/'gpu.json')
        assert st4['prime']==p and st4['fixture_sha256']==st['fixture_sha256']
        assert st4['operand_sha256']==sha(br/'zero-target-sketch.u16c')
        assert st4.get('without_explicit_shell_trace',False)==unconstrained
        assert bool(st4['nonzero_mass_shell_routes'])!=unconstrained
        assert (gd['prime'],gd['rows'],gd['columns'],gd['rank'])==(p,3072,1920,1750)
        assert st4['target_zero_weight_dimension']==gd['columns']-gd['rank']==170
        assert st4['pure_target_zero_weight_multiplicities']==dict(Maxwell=120,Einstein=50)
        tests[name]=dict(rank=1750,columns=1920,zero_weight=170,explicit_shell_trace_used=not unconstrained,
                         stage_sha256=sha(br/'stage.json'),gpu_sha256=sha(br/'gpu.json'))
    return dict(prime=p,imag=st['imag'],fixture_sha256=st['fixture_sha256'],
                quadratic=dict(rank=40909,dimension=45056,kernel=4147,
                    stage_sha256=sha(root/'stage.json'),gpu_sha256=sha(root/'rank.txt')),
                other=tests)


def seal(root,proof,global_lift,out):
    lift=load(global_lift)
    assert lift['scope'].startswith('Evidence for the companion selected exact-shell proof')
    tests=[ranks(root/f'right-presentation-{p}',p) for p in (257,509)]
    out.write_text(json.dumps(dict(
        schema='11d-frozen-selected-physical-right-presentation-proof-bound-receipt-v1',
        fields=tests,mathematical_proof_sha256=sha(proof),global_lift_receipt_sha256=sha(global_lift),
        generator_degree_zero_dimension=330,minimal_degree_one_relations=9152,
        exact_second_and_third_dimensions=[4147,10240],exact_degree_four_zero_weight=170,
        degree_four_no_q_rank=1750,
        scope='Finite rank evidence for the companion presentation proof, not a new independent off-shell K.'),
        indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    for x in ('root','proof','global_lift','out'):ap.add_argument(x,type=Path)
    seal(**vars(ap.parse_args()))
