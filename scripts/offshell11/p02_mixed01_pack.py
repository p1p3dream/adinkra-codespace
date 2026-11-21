#!/usr/bin/env python3
"""Pack the bounded (alpha,beta,p)=(0,1,0) closure slice, both orders."""
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LAYOUT = json.loads((ROOT/'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']
BLOCKS = [
    ('QGAUGEP1',0,0*231*352,231*352*4,'BF0'),
    ('QGAUGEP1',0,1*231*352,231*352*4,'BF1'),
    ('QGAUGEP1',1,0*32*352*231,352*231*4,'six_FB0'),
    ('QGAUGEP1',1,1*352*231,352*231*4,'six_FB1'),
    ('EQSUSYP1',1,0,352*352*2,'KF0'),
    ('FERMEUH1',1,1*352*352,352*352*2,'J9pair1'),
    ('FERMEUH1',2,1*32*352,32*352*4,'H9pair1'),
    ('BOSGAUH1',0,1*66*231,66*231*8,'boson_lift_pair1'),
    ('BOSGAUH1',1,1,4,'translation_p0_pair1'),
]

def sha(path):
    with path.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()

def main(out):
    out=Path(out)
    if out.exists() or Path(str(out)+'.json').exists(): raise FileExistsError('refusing overwrite')
    verified={}
    for key in sorted({r[0] for r in BLOCKS}):
        meta=LAYOUT[key]; path=ROOT/meta['path']
        assert path.stat().st_size==meta['expected_bytes'] and sha(path)==meta['sha256'],key
        verified[key]=meta['sha256']
    rows=[]
    with out.open('xb') as dst:
        for key,array,ordinal,count,label in BLOCKS:
            meta=LAYOUT[key]
            source_offset=meta['arrays'][array]['offset']+ordinal*meta['arrays'][array]['element_bytes']
            with (ROOT/meta['path']).open('rb') as f:
                f.seek(source_offset); data=f.read(count)
            assert len(data)==count
            offset=dst.tell(); dst.write(data)
            rows.append({'label':label,'source':key,'source_array':meta['arrays'][array]['name'],
                         'source_offset':source_offset,'packed_offset':offset,'bytes':count,
                         'sha256':hashlib.sha256(data).hexdigest()})
    assert int.from_bytes(out.read_bytes()[-4:],'little',signed=True)==0
    receipt={'schema':'offshell11-p02-mixed01-pack-v1','slice':{'charges':[0,1],'momentum':0},
             'source_sha256':verified,'blocks':rows,'packed_bytes':out.stat().st_size,
             'packed_sha256':sha(out)}
    Path(str(out)+'.json').write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(json.dumps(receipt,sort_keys=True))

if __name__=='__main__': main(sys.argv[1])
