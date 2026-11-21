#!/usr/bin/env python3
"""Exact external-vector descent of theta8 highest seeds."""
import argparse, gzip, hashlib, json, sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta4_separator_v2 as vector

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('grade',type=int,choices=(1,3))
    args=parser.parse_args()
    k=args.grade
    highest_path=BASE/f'coupled_vector_320_theta8_highest_k{k}_vector9_v1.json'
    out=BASE/f'coupled_vector_320_theta8_vector_descent_k{k}_v1.json'
    payload_path=BASE/f'coupled_vector_320_theta8_vector_descent_k{k}_v1.json.gz'
    assert not out.exists() and not payload_path.exists()
    highest=json.loads(highest_path.read_text())
    assert highest['passed'] and highest['radical_degree']==k
    seeds=[{(tuple(rad),tuple(act)):Fraction(value)
            for rad,act,value in basis}
           for basis in highest['basis']]
    rows,dependent=vector.descend_vector(seeds)
    assert len(rows)==9 and len(rows[0])==highest['multiplicity']
    encoded=json.dumps({'schema':'coupled-vector-320-theta8-vector-descent-payload-v1',
                        'grade':k,'copies':list(range(len(seeds))),
                        'rows':rows},separators=(',',':')).encode()
    with payload_path.open('wb') as raw:
        with gzip.GzipFile(filename='',mode='wb',fileobj=raw,
                           mtime=0,compresslevel=6) as gz:
            gz.write(encoded)
    report={
        'schema':'direct-splitting-coupled-vector-320-theta8-vector-descent-v1',
        'passed':True,'source_radical_degree':k,
        'copies':len(seeds),'dependent_lowering_paths_checked':dependent,
        'source_support_by_copy':[sum(len(row[j]) for row in rows)
                                  for j in range(len(seeds))],
        'payload':str(payload_path.relative_to(ROOT)),
        'payload_sha256':sha(payload_path),
        'bindings':{str(p.relative_to(ROOT)):sha(p)
                    for p in (highest_path,Path(vector.__file__),Path(__file__))},
        'boundary':'Exact abstract external-vector descent. Physical vector-parent source assembly and projected response on the old-only obstruction remain separate.'
    }
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'payload_bytes':payload_path.stat().st_size,
                      'support_by_copy':report['source_support_by_copy']}))

if __name__=='__main__':
    main()
