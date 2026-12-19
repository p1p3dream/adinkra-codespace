#!/usr/bin/env python3
"""Reconstruct N42 scalar receipt from the complete durable checkpoints; no physical replay."""
from hashlib import sha256
from pathlib import Path
import argparse,json,struct,subprocess
import numpy as np

import p05_full32_nonminimal_metric_n42_reversal as R

P=R.P
D=R.DIR
ITEM=struct.Struct('<QI')


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--workdir',type=Path,required=True)
    a=ap.parse_args(); w=a.workdir
    rec={}
    for f,h in R.FILES.items():
        b=(D/f).read_bytes();assert sha256(b).hexdigest()==h
        rec[f]=json.loads(b)
    stages={}
    for name in ('flipped-A1','flipped-A2','top','requests'):
        m=w/name/'manifest'
        head,run=m.read_text().splitlines()
        token,n,work,nxt,commits,peak,final,nfiles=head.split()
        _,num,size=map(int,run.split())
        assert final=='1' and nfiles=='1'
        out=w/name/f'run-{num}.bin';assert out.stat().st_size==size*ITEM.size
        stages[name]={'manifest_sha256':R.T.hfile(m),'binding':token,
                      'committed_inputs':int(n),'committed_work_or_groups':int(work),
                      'flush_commits':int(commits),'stage_peak_bytes':int(peak),
                      'output_terms':size,'output_sha256':R.T.hfile(out)}
    b=w/'B-opposite.bin';ang=w/'angular-N42.bin'
    assert stages['flipped-A1']['committed_inputs']==b.stat().st_size//12
    assert stages['flipped-A2']['committed_inputs']==stages['flipped-A1']['output_terms']
    assert stages['flipped-A2']['output_terms']==ang.stat().st_size//12
    assert stages['top']['committed_inputs']==ang.stat().st_size//12
    assert stages['requests']['committed_inputs']==stages['top']['output_terms']
    check=w/'cofactor-checkpoints.jsonl'
    ranges=list(map(json.loads,check.read_text().splitlines()))
    req=w/'requests'/f"run-{(w/'requests'/'manifest').read_text().splitlines()[1].split()[1]}.bin"
    size=stages['requests']['output_terms']; hh=stages['requests']['output_sha256']
    n=z=0
    with req.open('rb') as f:
        for r in ranges:
            a,b0=r['range'];assert a==n and b0>a and r['requests_sha256']==hh
            f.seek(a*12);assert ITEM.unpack(f.read(12))[0]==r['first_last_keys'][0]
            f.seek((b0-1)*12);assert ITEM.unpack(f.read(12))[0]==r['first_last_keys'][1]
            z=(z+r['partial'])%P;n=b0
            assert z==r['sum']
    assert n==size
    vals=np.memmap(req,dtype=[('k','<u8'),('a','<u4')],mode='r')
    last=0
    for i in range(0,len(vals),200000):
        block=vals[i:i+200000]
        assert int(block['k'][0])>last
        assert (block['k'][1:]>block['k'][:-1]).all()
        assert ((block['a']>0)&(block['a']<P)).all()
        last=int(block['k'][-1])
    # Only the saved 12-key control is replayed here, not the physical stream.
    sample=w/'eval-validation.bin'
    ref=R.Native.F.evaluator()
    expected=[]
    for k,c in R.T.items(sample):
        assert c==1
        l=R.T.dec(k,10)
        expected.append(ref({(l[:6],l[6:]):1})[0][1])
    ctl=subprocess.run([str(w/'cofactor'),str(w/'cofactor-matrices.txt'),str(sample),'1'],
                       check=True,text=True,capture_output=True).stdout.splitlines()
    assert len(expected)==12
    assert [int(x.split()[5]) for x in ctl[:-1]]==expected
    assert ctl[-1].split()[:3]==['done','12',str(sum(expected)%P)]
    denom=rec['p05_full32_nonminimal_metric_frame_contraction-20261203.json']['finite_comparison_common_denominator']
    matsha=R.T.hfile(w/'cofactor-matrices.txt')
    assert matsha=='2ad5cdec759e564687d3426c350766bdc16389214e61e0a5db64ec5e82971ff8'
    ind=-z*pow(16*denom,-1,P)%P
    orth=49961*(ind-40996)%P
    print(json.dumps({
      'schema':'p05-full32-nonminimal-metric-n42-reversal-checkpoint-v1',
      'bound_receipt_sha256':R.FILES,'prime':P,'disk_cap_bytes':R.O.DISK_CAP,'live_request_cap':450000,
      'Bpoly_source_sha256':R.Prefix.PREVIOUS_AXIS1_HASH,
      'Bpoly_flipped_eligible_sha256':R.T.hfile(b),'Bpoly_flipped_eligible_terms':b.stat().st_size//12,
      'rank_one_reversal_modes':R.eigen_checks(),
      'angular_output_sha256':R.T.hfile(ang),'angular_output_terms':ang.stat().st_size//12,
      'stages':stages,'cofactor_ranges':len(ranges),'distinct_cofactor_requests':n,
      'cofactor_checkpoint_sha256':R.T.hfile(check),
      'cofactor_matrices_sha256':matsha,
      'small_integer_reference_checks':len(expected),
      'finite_comparison_common_denominator':denom,
      'raw_independent_N42':z,'independent_N42':ind,'orthogonal_N42':orth,
      'switch_rule_partial_sum':(42444+16197*orth)%P,
      'scope':'Full N[4,2] scalar reconstructed from covered durable checkpoints. No projected scalar or later coefficient.',
    },indent=2))

if __name__=='__main__':main()
