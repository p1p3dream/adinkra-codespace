#!/usr/bin/env python3
"""Compare all 97 appended native operator columns with independent exact artifacts."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from run_g27_cartan_stonkbot import publish
from verify_descendant_prolongation_certificate import sha


def term(block,row,n,d,*axes):
    ex=[0]*11
    for a in axes:ex[a]+=1
    v=Fraction(n,d)
    return block,row,0,tuple(ex),v.numerator,v.denominator,0,1


def parse_row(r):
    return tuple(r[:3])+ (tuple(r[3]),) + tuple(r[4:])


def main():
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('binary','plan','S65','S32','output'):a.add_argument(k,type=Path)
    a.add_argument('--quick',action='store_true')
    a.add_argument('--jobs',type=int,default=6)
    z=a.parse_args()
    h,s=(json.loads(f.read_bytes()) for f in (z.S65,z.S32))
    R=h['Riemann_columns']
    T=s['columns']
    assert len(R)==65 and len(T)==32
    layouts={n:{sum(1<<i for i in z):k for k,z in enumerate(combinations(range(11),n))} for n in (2,4)}
    b=len(h['output_bivector_labels'])
    assert b==55
    metric=[]
    spinor=[]
    with TemporaryDirectory(prefix='fk-trace-released-native.') as tmp:
        def read(mode,c,release):
            sub='trace-released' if release else 'trace-compensated'
            f=Path(tmp)/f'{mode}-{c}-{sub}.ndjson'
            cmd=[str(z.binary.resolve()),f'adynkra-11d-{sub}-column',str(z.plan),mode,str(c),str(f)]
            q=subprocess.run(cmd,capture_output=True,text=True,check=True,timeout=120)
            assert len(q.stdout.splitlines())==1
            S=json.loads(q.stdout)
            assert S['source_dimension']==(2178 if release else 2081)
            assert S['source_parameter_dimension']==109 and S['plan_sha256']==sha(z.plan)
            with f.open() as f0:
                assert json.loads(next(f0))==S
                rows=[parse_row(json.loads(x)) for x in f0]
            assert len(rows)==len(set(rows))
            return rows
        def metric_check(k):
            c=R[k]
            expected=[]
            for i,j,a,t,x in c:
                expected.append(term('riemann',i*b+j,x,1,a,t))
                if i!=j:expected.append(term('riemann',j*b+i,x,1,a,t))
            D=read('F',2081+k,True)
            assert set(D)==set(expected),(k,len(D),len(expected))
            return len(D)
        def spinor_check(k):
            c=T[k]
            expected=[]
            assert c['spinor_source_column']==k
            for sector,part,degree in (('rarita','ordinary_Rarita_curl',2),
                                       ('trace_nonprimitive','extra_nonprimitive_descendant',4)):
                for j,m,t,n,dd in c[part]:
                    expected.append(term(sector,layouts[degree][m]*32+t,n,dd,j))
            D=read('F',2146+k,True)
            assert set(D)==set(expected),(k,len(D),len(expected))
            return len(D)
        with ThreadPoolExecutor(max_workers=z.jobs) as workers:
            metric.extend(workers.map(metric_check,(0,64) if z.quick else range(65)))
            spinor.extend(workers.map(spinor_check,(0,31) if z.quick else range(32)))
        gauges=(0,66,108) if z.quick else (0,10,11,65,66,97,98,108)
        for c in gauges:
            expected=read('K',c,False)
            direct=read('K',c,True)
            assert expected==direct and all(0<=r[1]<2081 for r in direct)
        if not z.quick:
            old=read('F',321,False)
            assert read('F',321,True)==old
    out={'schema':'11d-trace-released-native-appended-column-replay-v1',
         'inputs':{f.name:sha(f) for f in (z.binary,z.plan,z.S65,z.S32)},
         'S65_and_S32_appended_columns_match_independent_operators':len(metric)+len(spinor),
         'nonzero_appended_coefficients_compared':sum(metric)+sum(spinor),
         'new_metric_coefficients':sum(metric),
         'new_spinor_coefficients':sum(spinor),
         'unchanged_old_gauge_canaries':len(gauges),'unchanged_old_F_canaries':int(not z.quick)}
    publish(z.output,out)
    print(out,flush=True)


if __name__=='__main__':
    main()
