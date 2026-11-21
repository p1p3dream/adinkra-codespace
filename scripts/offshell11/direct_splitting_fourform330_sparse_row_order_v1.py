#!/usr/bin/env python3
"""Reorder exact sparse raising rows by length without altering the equations."""
import argparse
import hashlib
import json
import struct
from pathlib import Path


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('matrix',type=Path)
    args=parser.parse_args()
    source=args.matrix
    target=source.with_name(source.stem+'_sorted.bin')
    report=target.with_suffix('.json')
    with source.open('rb') as handle:
        header=handle.read(28)
        assert len(header)==28
        magic,version,width,nrows,nnz=struct.unpack('<8sIIIQ',header)
        assert magic==b'B4KERN01' and version==1
        rows=[];checked=0
        for i in range(nrows):
            prefix=handle.read(4);count=struct.unpack('<I',prefix)[0]
            entries=handle.read(8*count)
            assert len(entries)==8*count
            rows.append((count,i,prefix+entries));checked+=count
        assert checked==nnz and not handle.read(1)
    rows.sort(key=lambda row:(row[0],row[1]))
    with target.open('wb') as handle:
        handle.write(header)
        for _,_,row in rows:handle.write(row)
    assert target.stat().st_size==source.stat().st_size
    data={'schema':'direct-splitting-fourform330-sparse-row-order-v1',
          'passed':True,'source':str(source),'target':str(target),
          'source_sha256':sha(source),'target_sha256':sha(target),
          'columns':width,'rows':nrows,'nonzero_entries':nnz,
          'row_count_histogram':{str(count):sum(1 for x in rows if x[0]==count)
                                 for count in sorted({x[0] for x in rows})},
          'boundary':'Row permutation only. Exact matrix equations unchanged; modular rank and basis still need certification.'}
    report.write_text(json.dumps(data,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'target':str(target),'sha256':sha(target),
                      'rows':nrows,'nonzero_entries':nnz}))


if __name__=='__main__':main()
