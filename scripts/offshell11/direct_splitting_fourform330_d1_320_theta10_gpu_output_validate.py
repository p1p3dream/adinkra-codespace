#!/usr/bin/env python3
"""Independently parse every sorted CUDA output key and coefficient."""
import gzip
import hashlib
import json
import struct
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
EXPECTED={0:(104896,'a42eab8308d29611a3c8abe454681bf3103290cd11c7ee7442c655c34739f54e'),
          1:(1655808,'ea857b4c9fc71e0560c87c7bf01ffaaf86a69987b00d5aa9fd871d51550a5e7c'),
          2:(9683520,'8ae61e21d8ac2d98fd56d2a67affa5b2f67ce3c96880f22042b03e76e0ba5e20')}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def check(grade):
    path=BASE/f'j{grade}_gpu_256.bin.gz'
    digest=hashlib.sha256();count=0;previous=-1;first=None;last=None
    with gzip.open(path,'rb') as handle:
        header=handle.read(16);digest.update(header)
        if len(header)!=16 or header[:8]!=b'TH10OUT1':raise AssertionError('output header')
        expected=struct.unpack('<Q',header[8:])[0]
        if expected!=EXPECTED[grade][0]:raise AssertionError('target key count')
        while count<expected:
            n=min(1<<19,expected-count)
            raw=handle.read(24*n)
            if len(raw)!=24*n:raise AssertionError('short output')
            digest.update(raw)
            for key,re,im in struct.iter_unpack('<Qqq',raw):
                if key<=previous:raise AssertionError('unsorted/duplicate key')
                previous=key
                if first is None:first=key
                last=key
                a=key>>37;alpha=(key>>32)&31;mask=key&0xffffffff
                if not 0<=a<11 or not 0<=alpha<32:
                    raise AssertionError('output vector-spinor key')
                if mask.bit_count()!=9 or (mask&65535).bit_count()!=grade:
                    raise AssertionError('output theta/radical degree')
                if re or im:raise AssertionError(('nonzero CUDA target',grade,key,re,im))
            count+=n
        if handle.read(1):raise AssertionError('trailing output')
    if digest.hexdigest()!=EXPECTED[grade][1]:raise AssertionError('raw output SHA')
    return {'grade':grade,'target_keys':count,'first_key':first,'last_key':last,
            'nonzero_keys':0,'raw_sha256':digest.hexdigest(),
            'gzip_sha256':sha(path),'gzip_bytes':path.stat().st_size}


def main():
    grades=[check(j) for j in range(3)]
    report={'schema':'direct-splitting-fourform330-theta10-gpu-output-validate-v1',
            'passed':True,'grades':grades,
            'bindings':{str((BASE/f'j{j}_gpu_256.bin.gz').relative_to(ROOT)):
                        grade['gzip_sha256'] for j,grade in enumerate(grades)},
            'boundary':'Complete parse of sorted GPU target-key outputs, all values zero. '
                       'Physical source assembly, action ABI and CUDA execution controls '
                       'are bound by separate receipts.'}
    out=BASE/'theta10_19term_gpu_output_validate.json'
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'target_keys':[x['target_keys'] for x in grades]}))


if __name__=='__main__':main()
