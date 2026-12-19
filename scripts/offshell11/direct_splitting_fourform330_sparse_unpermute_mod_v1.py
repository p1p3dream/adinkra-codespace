#!/usr/bin/env python3
"""Map modular highest vectors from static minimum-degree order to native columns."""
import argparse
import hashlib
import json
import struct
from pathlib import Path


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('matrix',type=Path)
    parser.add_argument('prime',type=int)
    parser.add_argument('--variant',choices=('mindeg','fast','fast2','fast3','fast5'),default='fast2')
    args=parser.parse_args()
    native=args.matrix
    stem=native.with_suffix('')
    transformed=native.with_name(stem.name+'_mindeg.bin')
    perm_path=transformed.with_suffix('.perm.bin')
    suffix=f'_{args.variant}_p{args.prime}'
    mod_path=native.with_name(stem.name+suffix+'.bin')
    out=native.with_name(stem.name+f'_p{args.prime}.bin')
    report=out.with_suffix('.json')
    with native.open('rb') as handle:
        magic,version,width,nrows,nnz=struct.unpack('<8sIIIQ',handle.read(28))
        assert magic==b'B4KERN01' and version==1
    with perm_path.open('rb') as handle:
        new_to_old=struct.unpack(f'<{width}I',handle.read(width*4))
        assert not handle.read(1)
    assert sorted(new_to_old)==list(range(width))
    with mod_path.open('rb') as source,out.open('wb') as target:
        magic=source.read(8)
        header=source.read(24)
        version,prime,mod_width,rank,nullity,mod_rows=struct.unpack('<6I',header)
        assert magic==b'B4MOD001' and version==1 and prime==args.prime
        assert mod_width==width and mod_rows==nrows and rank+nullity==width
        target.write(magic+header)
        old_free=[]
        for _ in range(nullity):
            new_free=struct.unpack('<I',source.read(4))[0]
            residues=struct.unpack(f'<{width}I',source.read(width*4))
            old=[0]*width
            for new,old_index in enumerate(new_to_old):old[old_index]=residues[new]
            free=new_to_old[new_free]
            assert old[free]==1
            old_free.append(free)
            target.write(struct.pack('<I',free))
            target.write(struct.pack(f'<{width}I',*old))
        assert not source.read(1)
    data={'schema':'direct-splitting-fourform330-sparse-unpermute-mod-v1',
          'passed':True,'prime':prime,'variant':args.variant,'width':width,'rows':nrows,
          'rank':rank,'nullity':nullity,'old_free_columns':old_free,
          'native_matrix_sha256':sha(native),
          'transformed_matrix_sha256':sha(transformed),
          'permutation_sha256':sha(perm_path),
          'transformed_mod_sha256':sha(mod_path),
          'native_mod_sha256':sha(out),
          'boundary':'Column permutation inversion only. Exact raising residual and two-prime reconstruction remain required.'}
    report.write_text(json.dumps(data,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'output':str(out),'sha256':sha(out),
                      'rank':rank,'nullity':nullity,'free':len(old_free)}))


if __name__=='__main__':main()
