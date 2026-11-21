#!/usr/bin/env python3
"""Independent exact six-column grade18 sparse-row audit."""
import hashlib
import json
import struct
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
RUN = P06 / 'curvature-fourform-grade18-geometric-stream-v1'
SOURCE = P06 / 'actual-image-curvature-fourform-grade18-geometric-stream-rank.json'
OUT = P06 / 'actual-image-curvature-fourform-grade18-stream-independent-audit.json'

def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()

def read(path, grade):
    raw = path.read_bytes()
    assert raw[:8] == b'P06GAV1\0'
    cells, actual = struct.unpack_from('<II', raw, 8)
    assert cells == 1639960 and actual == grade
    cursor = 16
    out = []
    for _ in range(4):
        count, = struct.unpack_from('<I', raw, cursor)
        cursor += 4
        block = {}
        for _ in range(count):
            cell, value = struct.unpack_from('<Iq', raw, cursor)
            cursor += 12
            assert cell < cells and value and cell not in block
            block[cell] = value
        out.append(block)
    assert cursor == len(raw)
    return out

def rank(rows):
    rows = [[Fraction(x) for x in row] for row in rows]
    pivots = []
    for col in range(6):
        at = len(pivots)
        ix = next((j for j in range(at, len(rows)) if rows[j][col]), None)
        if ix is None: continue
        rows[at], rows[ix] = rows[ix], rows[at]
        v = rows[at][col]
        rows[at] = [x / v for x in rows[at]]
        for j in range(len(rows)):
            if j != at and rows[j][col]:
                v = rows[j][col]
                rows[j] = [x - v*y for x,y in zip(rows[j],rows[at])]
        pivots.append(col)
    return len(pivots), pivots, rows

def null(rows):
    width = 6
    n, pivots, reduced = rank(rows)
    basis=[]
    for free in range(width):
        if free in pivots: continue
        v=[Fraction(0)]*width
        v[free]=1
        for j,p in enumerate(pivots): v[p]=-reduced[j][free]
        basis.append(v)
    return basis

def main():
    old=json.loads(SOURCE.read_text())
    manifest=P06/'actual-image-curvature-fourform-grade18-regular-manifest.json'
    entries=json.loads(manifest.read_text())['available_geometric_columns']
    assert old['manifest_sha256']==sha(manifest)
    blocks=[]
    for item in entries:
        path=RUN/(item['name']+'.bin')
        blocks.append(read(path,item['formal_degree']))
        assert old['modes'][item['name']]['primary_sha256']==sha(path)
        for mode in ('replay','memcheck','synccheck'):
            assert sha(RUN/(item['name']+'-'+mode+'.bin'))==sha(path)
        assert sha(RUN/(item['name']+'-mutation.bin'))!=sha(path)
    summary={}
    for label,op in (('plus',1),('minus',2)):
        proof=old['branches'][label]
        crows=[w['row'] for w in proof['constraint_witnesses']]
        allfive=crows+[w['row'] for w in proof['image_witnesses']]
        assert rank(crows)[0]==3 and rank(allfive)[0]==5
        ck=null(crows)
        fk=null(allfive)
        assert len(ck)==3 and len(fk)==1
        counts=[]
        for channel in (op,3,0):
            cells=set().union(*(col[channel] for col in blocks))
            counts.append(len(cells))
            for cell in cells:
                row=[col[channel].get(cell,0) for col in blocks]
                assert all(sum(x*y for x,y in zip(row,v))==0 for v in fk)
                if channel!=0:
                    assert all(sum(x*y for x,y in zip(row,v))==0 for v in ck)
        assert sum(counts[:2])==proof['constraint_rows_checked']
        assert sum(counts)==proof['constraint_plus_image_rows_checked']
        for witness in proof['constraint_witnesses']+proof['image_witnesses']:
            assert witness['row']==[col[witness['operator']].get(witness['cell'],0) for col in blocks]
        summary[label]={'constraint_rank':3,'constraint_nullity':3,
                        'combined_rank':5,'constrained_image_rank':2,
                        'all_row_counts':counts,'witnesses_recomputed':5,
                        'all_row_null_orthogonality':True}
    assert old['branches']['plus']['integer_kernel_basis']==old['branches']['minus']['integer_kernel_basis']
    report={'schema':'p06-grade18-stream-independent-audit-v1','passed':True,
            'complete_g18':False,'branches':summary,
            'source_sha256':sha(SOURCE),'manifest_sha256':sha(manifest),
            'scope':'Exact all-row constraints and Fhat rank on six geometric longitudinal sources only. Two hook columns remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(OUT,sha(OUT))
if __name__=='__main__': main()
