#!/usr/bin/env python3
"""Read-only remote full47 sparse stream and exact C-span audit."""
from __future__ import annotations

from hashlib import sha256
import itertools
import json
from pathlib import Path
import struct
import sys


ROOT = Path(sys.argv[1])
P06 = ROOT / "docs/11d-offshell-work/P06"
RUN = P06 / "curvature-fourform-grade8-full47-allcharge-v1"
HASHES = P06 / "actual-image-curvature-fourform-grade8-full47-allcharge-gpu-remote-hashes-v1.json"
MANIFEST = P06 / "actual-image-curvature-fourform-grade8-full47-allcharge-gpu-manifest-v1.json"
RANK = P06 / "actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json"
OUT = Path(sys.argv[2])
PRIMES = (1000003, 1000033, 1000037)


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def det3(m):
    a,b,c=m[0];d,e,f=m[1];g,h,i=m[2]
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def adj3(m):
    a,b,c=m[0];d,e,f=m[1];g,h,i=m[2]
    return [[e*i-f*h,c*h-b*i,b*f-c*e],
            [f*g-d*i,a*i-c*g,c*d-a*f],
            [d*h-e*g,b*g-a*h,a*e-b*d]]


def modular_rank(rows, prime):
    basis={}
    for row in rows:
        v=[x%prime for x in row]
        for p in sorted(basis):
            if v[p]:
                a=v[p];v=[(x-a*y)%prime for x,y in zip(v,basis[p])]
        p=next((j for j,x in enumerate(v) if x),None)
        if p is not None:
            a=pow(v[p],-1,prime)
            basis[p]=[(x*a)%prime for x in v]
    return len(basis)


def main():
    assert not OUT.exists()
    hashes=json.loads(HASHES.read_text())
    manifest=json.loads(MANIFEST.read_text())
    rank=json.loads(RANK.read_text())
    assert hashes['passed'] and manifest['passed'] and rank['passed']
    assert hashes['manifest_sha256']==digest(MANIFEST)
    assert len(hashes['entries'])==len(manifest['ordered_columns'])==47
    rows=[{}, {}, {}]  # C channels 1,2,3 by cell.
    wanted={item['cell'] for sign in ('plus','minus')
            for item in rank['branches'][sign]['image_witnesses']}
    image={cell:[0]*47 for cell in wanted}
    columns=[]
    for col,(expected,source) in enumerate(zip(hashes['entries'],manifest['ordered_columns'])):
        assert expected['index']==source['index']==col
        assert expected['degree']==source['formal_degree']
        normal=RUN/f'column{col:02d}-normal.bin'
        replay=RUN/f'column{col:02d}-replay.bin'
        blob=normal.read_bytes()
        nh=sha256(blob).hexdigest()
        rh=digest(replay)
        assert nh==rh==expected['normal_binary_sha256']
        assert blob[:8]==b'P06GAV1\0'
        cells,degree=struct.unpack_from('<II',blob,8)
        assert cells==1639960 and degree==expected['degree']
        offset=16;counts=[];maxima=[]
        for channel in range(4):
            count,=struct.unpack_from('<I',blob,offset);offset+=4
            end=offset+12*count
            previous=-1;maximum=0
            for cell,value in struct.iter_unpack('<Iq',blob[offset:end]):
                assert previous<cell<cells and value
                previous=cell;maximum=max(maximum,abs(value))
                if channel==0:
                    if cell in image:image[cell][col]=value
                else:
                    row=rows[channel-1].setdefault(cell,[0]*47)
                    row[col]=value
            offset=end;counts.append(count);maxima.append(maximum)
        assert offset==len(blob)
        assert counts[0]==expected['image_nonzero']
        assert counts[1:]==expected['membership_nonzero']
        assert maxima[0]==expected['image_max_abs']
        assert maxima[1:]==expected['membership_maximum']
        columns.append({'index':col,'degree':degree,'normal_replay_sha256':nh,
                        'channel_counts':counts,'channel_max_abs':maxima})
        print('parsed',col,counts,flush=True)
    branches={}
    for sign,channel in (('plus',1),('minus',2)):
        branch=rank['branches'][sign]
        witnesses=branch['C_witnesses']
        assert len(witnesses)==3
        basis=[]
        for item in witnesses:
            assert item['channel'] in (channel,3)
            got=rows[item['channel']-1][item['cell']]
            assert got==item['row']
            basis.append(got)
        pivots=next((triple for triple in itertools.combinations(range(47),3)
                     if det3([[b[p] for p in triple] for b in basis])),None)
        assert pivots is not None
        m=[[b[p] for p in pivots] for b in basis]
        d=det3(m);adj=adj3(m)
        checked=0
        for c in (channel,3):
            for cell,row in rows[c-1].items():
                assert any(row)
                coeff=[sum(row[pivots[i]]*adj[i][k] for i in range(3)) for k in range(3)]
                assert all(d*row[j]==sum(coeff[k]*basis[k][j] for k in range(3))
                           for j in range(47)),(sign,c,cell)
                checked+=1
        assert checked==branch['C_nonzero_rows_checked_exactly']==60612
        full=basis[:]
        for item in branch['image_witnesses']:
            assert image[item['cell']]==item['row']
            full.append(image[item['cell']])
        assert len(full)==47
        modular={str(p):modular_rank(full,p) for p in PRIMES}
        assert all(v==47 for v in modular.values())
        branches[sign]={'C_exact_rank':3,'C_kernel_dimension':44,
                        'C_rows_checked_exactly':checked,'C_pivot_columns':list(pivots),
                        'C_pivot_minor':str(d),'joint_witness_rows':47,
                        'joint_modular_ranks':modular,'Fhat_rank_on_C_kernel':44}
        print(sign,checked,modular,flush=True)
    report={'schema':'p06-grade8-full47-remote-sparse-independent-v1','passed':True,
            'manifest_sha256':digest(MANIFEST),'remote_hashes_sha256':digest(HASHES),
            'remote_rank_sha256':digest(RANK),'columns':columns,'branches':branches,
            'scope':'Independent remote byte parse/hash of all47 normal and replay sparse binaries, exact span check of every C row against three witness rows, and full-rank modular check of 44 full-charge Fhat witness rows in each sign. Complete grade-eight source provenance is separately audited. This is source/image triage, not a null-selector or global parent verdict.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(OUT,digest(OUT),flush=True)


if __name__=='__main__':main()
