#!/usr/bin/env python3
"""Static minimum-column-degree permutation for exact sparse raising matrices."""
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
    source=args.matrix;target=source.with_name(source.stem+'_mindeg.bin')
    permutation=target.with_suffix('.perm.bin');receipt=target.with_suffix('.json')
    with source.open('rb') as handle:
        header=handle.read(28)
        magic,version,width,nrows,nnz=struct.unpack('<8sIIIQ',header)
        assert magic==b'B4KERN01' and version==1
        degree=[0]*width;rows=[];seen=0
        for rowid in range(nrows):
            count=struct.unpack('<I',handle.read(4))[0]
            raw=handle.read(8*count)
            entries=[struct.unpack_from('<Ii',raw,8*i) for i in range(count)]
            assert all(entries[i][0]<entries[i+1][0] for i in range(count-1))
            rows.append(entries);seen+=count
            for col,_ in entries:degree[col]+=1
        assert seen==nnz and not handle.read(1)
    new_to_old=sorted(range(width),key=lambda i:(degree[i],i))
    old_to_new=[0]*width
    for new,old in enumerate(new_to_old):old_to_new[old]=new
    mapped=[]
    for i,row in enumerate(rows):
        entries=sorted((old_to_new[col],value) for col,value in row)
        mapped.append((len(entries),i,entries))
    mapped.sort(key=lambda x:(x[0],x[1]))
    with target.open('wb') as handle:
        handle.write(header)
        for count,_,entries in mapped:
            handle.write(struct.pack('<I',count))
            for col,value in entries:handle.write(struct.pack('<Ii',col,value))
    with permutation.open('wb') as handle:
        handle.write(struct.pack(f'<{width}I',*new_to_old))
    assert target.stat().st_size==source.stat().st_size
    data={'schema':'direct-splitting-fourform330-sparse-min-degree-v1',
          'passed':True,'source':str(source),'target':str(target),
          'source_sha256':sha(source),'target_sha256':sha(target),
          'permutation_sha256':sha(permutation),'columns':width,'rows':nrows,
          'nonzero_entries':nnz,'min_column_degree':min(degree),
          'max_column_degree':max(degree),
          'boundary':'Invertible static column permutation and row permutation only. Modular and exact validation remain required.'}
    receipt.write_text(json.dumps(data,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'target':str(target),'sha256':sha(target),
                      'permutation':str(permutation),'permutation_sha256':sha(permutation)}))


if __name__=='__main__':main()
