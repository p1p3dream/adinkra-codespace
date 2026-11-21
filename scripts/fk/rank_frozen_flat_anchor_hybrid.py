#!/usr/bin/env python3
"""Verify staged exact anchor ranks with the sparse plus CUDA rank path."""
import argparse
from pathlib import Path
import subprocess

from run_frozen_flat_top_leading import load,put,sh


def command(exe,*args):
    import json
    return json.loads(subprocess.check_output([str(exe),*map(str,args)]))


def run(where,peel,gpu):
    f=where/'layout.json'; L=load(f); results={}
    for x in L['leading_source_anchor_cases']:
        name=x['name']; m=x['rows']; n=x['columns']; null=x['independent_Hom_dimension']
        p=where/x['coo']; assert sh(p)==x['sha256']
        Q=dict(rows=m,columns=n,input_sha256=sh(p),prime=257)
        if not m:
            assert p.stat().st_size==16 and n==null
            Q['rank']=0
        else:
            T=where/(name+'.tail')
            # Large sparse systems become dense long before the last 2,048
            # columns. Give that dense tail to the GPU before host fill grows.
            base=12000 if n>=100000 else 2048 if n>=2000 else 0
            tail=0 if n<128 else min(n,max(64,2*null,base))
            a=command(peel,m,n,p,tail,T)
            assert [a['rows'],a['columns'],a['prime']]==[m,n,257]
            Q.update(rank=a['sparse_rank'],peel=a,tail_sha256=sh(T))
            target=n-null-a['sparse_rank']
            if target:
                assert target<=a['tail_columns'] and a['tail_rows']>=target
                b=command(gpu,a['tail_rows'],a['tail_columns'],T,
                          a['tail_columns']+128,709825,target)
                assert [b['source_rows'],b['columns'],b['input_nonzero'],b['prime']]==[
                    a['tail_rows'],a['tail_columns'],a['tail_nonzero'],257]
                Q['rank']+=b['rank_lower_bound'];Q['gpu']=b
            assert Q['rank']==n-null
        results[name]=Q
        print(name,n,Q['rank'],flush=True)
    put(where/'gpu.json',dict(layout_sha256=sh(f),results=results,
                              executables={k.name:sh(k) for k in (peel,gpu)}))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('where','peel','gpu'):p.add_argument(k,type=Path)
    run(**vars(p.parse_args()))
