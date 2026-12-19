#!/usr/bin/env python3
"""Independent exact sparse-row audit of all eight grade18 source lines."""
import hashlib
import json
import struct
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
GEOM=P06/'curvature-fourform-grade18-geometric-stream-v1'
HOOK=P06/'curvature-fourform-grade18-hooks-stream-v1'
SOURCE=P06/'actual-image-curvature-fourform-grade18-full-eight-stream-rank.json'
OUT=P06/'actual-image-curvature-fourform-grade18-full-eight-independent-audit.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(path,grade):
    raw=path.read_bytes();assert raw[:8]==b'P06GAV1\0'
    cells,d=struct.unpack_from('<II',raw,8);assert cells==1639960 and d==grade
    cursor=16;out=[]
    for _ in range(4):
        n,=struct.unpack_from('<I',raw,cursor);cursor+=4;block={}
        for _ in range(n):
            cell,value=struct.unpack_from('<Iq',raw,cursor);cursor+=12
            assert cell<cells and value and cell not in block
            block[cell]=value
        out.append(block)
    assert cursor==len(raw)
    return out
def echelon(rows,width):
    a=[[Fraction(x) for x in row] for row in rows];piv=[]
    for col in range(width):
        k=len(piv);idx=next((j for j in range(k,len(a)) if a[j][col]),None)
        if idx is None:continue
        a[k],a[idx]=a[idx],a[k];z=a[k][col];a[k]=[x/z for x in a[k]]
        for j in range(len(a)):
            if j!=k and a[j][col]:
                z=a[j][col];a[j]=[x-z*y for x,y in zip(a[j],a[k])]
        piv.append(col)
    ker=[]
    for free in range(width):
        if free in piv:continue
        v=[Fraction(0)]*width;v[free]=1
        for j,p in enumerate(piv):v[p]=-a[j][free]
        ker.append(v)
    return len(piv),ker
def determinant3(a):
    return a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])-a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])+a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0])
def main():
    old=json.loads(SOURCE.read_text());assert old['raw_gpu_row_arithmetic_passed']
    manifest=json.loads((P06/'actual-image-curvature-fourform-grade18-regular-manifest.json').read_text())
    entries=[(GEOM,e['name'],e['formal_degree']) for e in manifest['available_geometric_columns']]
    entries.extend([(HOOK,'q3-20100',8),(HOOK,'q4-20010',6)])
    assert old['ordered_columns']==[x[1] for x in entries]
    cols=[]
    for folder,name,grade in entries:
        path=folder/(name+'.bin');cols.append(read(path,grade))
        assert old['seals'][name]['primary_sha256']==sha(path)
        for mode in ('replay','memcheck','synccheck'):
            assert sha(folder/(name+'-'+mode+'.bin'))==sha(path)
        assert sha(folder/(name+'-mutation.bin'))!=sha(path)
    summary={}
    for label,op in (('plus',1),('minus',2)):
        rec=old['branches'][label]
        cr=[r['row'] for r in rec['constraint_witnesses']]
        fr=cr+[r['row'] for r in rec['extra_image_witnesses']]
        rank,kc=echelon(cr,8);full,kf=echelon(fr,8)
        assert rank==3 and len(kc)==5 and full==6 and len(kf)==2
        counts=[]
        for channel in (op,3,0):
            cells=set().union(*(col[channel] for col in cols));counts.append(len(cells))
            for cell in cells:
                row=[col[channel].get(cell,0) for col in cols]
                assert all(sum(x*y for x,y in zip(row,v))==0 for v in kf)
                if channel!=0:assert all(sum(x*y for x,y in zip(row,v))==0 for v in kc)
        assert sum(counts[:2])==rec['constraint_all_rows_checked']
        assert sum(counts)==rec['constraint_plus_image_all_rows_checked']
        for witness in rec['constraint_witnesses']+rec['extra_image_witnesses']:
            assert witness['row']==[col[witness['operator']].get(witness['cell'],0) for col in cols]
        intker=rec['integer_kernel_basis']
        assert all(all(sum(v*w for v,w in zip(row,k))==0 for row in cr) for k in intker)
        image=[[sum(intker[k][i]*cols[i][0].get(cell,0) for i in range(8))
                for k in rec['three_image_minor_columns']] for cell in rec['three_image_minor_rows']]
        assert image==rec['three_image_minor_matrix']
        assert determinant3(image)==rec['three_image_minor']!=0
        summary[label]={'constraint_rank':rank,'constraint_nullity':len(kc),
                        'combined_rank':full,'constrained_image_rank':full-rank,
                        'all_row_counts':counts,'image_minor':rec['three_image_minor'],
                        'all_row_null_orthogonality':True}
    assert old['branches']['plus']['integer_kernel_basis']==old['branches']['minus']['integer_kernel_basis']
    source_q3=P06/'actual-image-curvature-fourform-grade18-hook-regular-field-independent-audit.json'
    source_q4=P06/'actual-image-curvature-fourform-grade18-q4-field-replay.json'
    assert json.loads(source_q3.read_text())['passed'] and json.loads(source_q4.read_text())['passed']
    assert old['passed'] and old['source_channels_complete'] and old['valid_regular_source_inference']
    report={'schema':'p06-grade18-full-eight-independent-audit-v1','passed':True,
            'raw_gpu_row_arithmetic_passed':True,'branches':summary,
            'source_channels_complete':True,
            'regular_source_typing_status':'q3 independent field pairing and q4 independent field replay both passed',
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (SOURCE,source_q3,source_q4)},
            'scope':'All-row exact rank on complete eight-channel strict regular grade18 source family at p=z longitudinal120. Free nonzero hook scales do not change ranks. Null selector, intrinsic unit and off-shell closure remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(OUT,sha(OUT))
if __name__=='__main__':main()
