#!/usr/bin/env python3
"""Reconstruct both 128 by 128 physical tensors from saved free records."""
import hashlib
import json
import struct
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
INPUT=BASE/'actual-image-selector-n1-128-live-total768-physical-source.json'
OUT=BASE/'actual-image-selector-n1-128-live-physical-independent-audit.json'

def main():
    import sys
    sys.path.insert(0,str(ROOT/'scripts/offshell11'))
    import p06_grade24_h3_type768_physical_source as adapter
    typed=json.loads(INPUT.read_text())
    p=adapter.PHYS.read_bytes()
    gamma=np.array(struct.unpack_from('<11264b',p,16392),dtype=np.int64).reshape(11,32,32)[2:11,16:,16:]
    reps=np.array(struct.unpack_from('<149248i',adapter.REPS.read_bytes(),2120),dtype=np.int64).reshape(583,256)
    lift=np.array([reps[231+(j+2)*32+(alpha+16),128:256]
                   for j in range(9) for alpha in range(16)],dtype=np.int64)
    assert np.array_equal(lift[:128],np.eye(128,dtype=np.int64))
    trace=np.zeros((16,144),dtype=np.int64)
    for j in range(9):
        trace[:,j*16:(j+1)*16]=gamma[j]
    out=[]
    for entry in typed['entries']:
        by_radial={}
        for left,rad,right,x,y in entry['free_records']:
            assert 0<=left<128 and 128<=right<256
            data=by_radial.setdefault(rad,[np.zeros((128,128),dtype=np.int64),
                                           np.zeros((128,128),dtype=np.int64)])
            data[0][left,right-128]=x
            data[1][left,right-128]=y
        full_support=0; checks=0
        for data in by_radial.values():
            for free in data:
                matrix=lift@free@lift.T
                assert not np.any(trace@matrix)
                assert not np.any(matrix@trace.T)
                assert np.array_equal(matrix[:128,:128],free)
                full_support+=np.count_nonzero(matrix)
                checks+=2*16*144
        assert full_support==entry['full_physical_support']
        assert len(entry['free_records'])==entry['free_record_count']
        out.append({'left_dimension':entry['left_dimension'],
                    'free_records':len(entry['free_records']),
                    'full_physical_support':int(full_support),
                    'gamma_trace_zero_checks':checks})
    receipt={'schema':'p06-selector-n1-128-live-physical-independent-audit-v1',
             'passed':True,'input_sha256':hashlib.sha256(INPUT.read_bytes()).hexdigest(),
             'entries':out,
             'scope':'Independent reconstruction from the saved free128 by free128 records, both gamma-trace checks and full support. Does not audit abstract Clebsch normalization, source constraints, or selector.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(hashlib.sha256(OUT.read_bytes()).hexdigest(),out)

if __name__=='__main__':main()
