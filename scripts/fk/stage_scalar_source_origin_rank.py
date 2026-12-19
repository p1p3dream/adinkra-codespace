#!/usr/bin/env python3
"""Stage exact XOR blocks of the literal scalar-source gauge on origin jets."""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache, reduce
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from operator import xor
from pathlib import Path
import struct

import numpy as np

from certify_scalar_source_origin import load_bracket, sparse_column_entries

P = 257
I = 16


def residue(z):
    return sum(x.numerator*pow(x.denominator,-1,P)*v for x,v in zip(z,(1,I))) % P


def mx(axes):
    return reduce(xor,axes,0)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ('translation','gauges','stage','manifest'):
        ap.add_argument(name,type=Path)
    args=ap.parse_args()
    args.stage.mkdir(parents=True,exist_ok=True)
    bracket,bypair=load_bracket(args.translation)
    momentum=[]
    for axis in range(11):
        w={a^b for (p,a,b) in bracket if p==axis}
        assert len(w)==1
        momentum.append(w.pop())
    native=json.loads(args.gauges.read_bytes())['columns']
    gauges=[]
    for c in native:
        if c['degree']==1:
            continue
        f=sparse_column_entries(c)
        tags={a^b for a,b in f}
        assert len(tags)==1
        terms=sorted((a,b,residue(v)) for (a,b),v in f.items() if residue(v))
        terms+=sorted((b,a,residue(v)) for (a,b),v in f.items() if a!=b and residue(v))
        gauges.append((tags.pop(),terms))
    assert len(gauges)==517

    @lru_cache(None)
    def basis(w, order):
        return [(p,d) for p in range(-1, 11 if order==2 else 0)
                for k in [w-2*(p>=0)] if k>=0 for d in combinations(range(32),k)]

    def tag(key):
        p,d=key
        return (momentum[p] if p>=0 else 0)^mx(d)

    brackets={k:tuple((a,residue(v)) for a,v in m.items()) for k,m in bypair.items()}
    @lru_cache(None)
    def left(d,key,order):
        p,word=key
        j=sum(a<d for a in word)
        out=[]
        if d not in word:
            out.append(((p,word[:j]+(d,)+word[j:]),-1 if j&1 else 1))
        if order==2 and p==-1:
            for j,b in enumerate(word):
                if b>d: break
                coeff=(-1 if j&1 else 1)*(1 if b==d else 2)
                out.extend(((a,word[:j]+word[j+1:]),coeff*v)
                           for a,v in brackets.get((d,b),()))
                if b==d: break
        assert all(tag(k)==d^tag(key) for k,_ in out)
        return out

    params={'translation':sha256(args.translation.read_bytes()).hexdigest(),
            'actual_literal_gauge_matrices':sha256(args.gauges.read_bytes()).hexdigest()}
    cases=[]
    for grade,order in [(2,1),(3,1),(4,2)]:
        rows=defaultdict(dict)
        for i in range(32):
            for m in basis(grade-1,order):
                b=rows[i^tag(m)]
                b[i,m]=len(b)
        coeffs=defaultdict(list)
        for m in basis(grade-2,order):
            coeffs[tag(m)].append(m)
        target=Counter(tag(m) for m in basis(grade,order))
        defect=Counter(momentum) if grade==2 else Counter()
        if grade==4:
            defect=Counter(momentum[a]^momentum[b] for a,b in combinations_with_replacement(range(11),2))
        for t in range(32):
            row=rows[t]
            m=len(row)
            cells=[]
            cid=0
            for gt,terms in gauges:
                for inp in coeffs[gt^t]:
                    col={}
                    for a,b,v in terms:
                        for mon,c in left(b,inp,order):
                            k=row[a,mon]
                            col[k]=(col.get(k,0)+c*v)%P
                    cells.extend(((cid*m+i)<<16)|v for i,v in sorted(col.items()) if v)
                    cid+=1
            nnz=len(cells)
            data=b'FKRCOO01'+struct.pack('<Q',nnz)+np.asarray(cells,dtype='<u8').tobytes()
            w=[grade,t,0]
            filename=args.stage/('w-'+'_'.join(map(str,w))+'.coo')
            filename.write_bytes(data)
            rank=m-target[t]-defect[t]
            cases.append({'doubled_weight':w,'projection_rows':m,'source_columns':cid,
                          'target_rows':rank,'rank_lower_bound':rank,'wire_format':'FKRCOO01',
                          'residue_matrix_sha256':sha256(data).hexdigest(),'wire_bytes':len(data),
                          'scalar_image_dimension':target[t],'specialization_defect_dimension':defect[t],
                          'exterior_plus_PBW_total_grade':grade,'momentum_jet_order':order})
            if t==31:
                print(f'grade {grade}, order {order}: {sum(x["rank_lower_bound"] for x in cases if x["exterior_plus_PBW_total_grade"]==grade)}',flush=True)
            tmp=args.manifest.with_suffix('.json.tmp')
            tmp.write_text(json.dumps({'schema':'11d-scalar-origin-literal-G2-G5-GPU-stage-v1',
                                       'prime':P,'inputs':params,'blocks':cases},indent=2)+'\n')
            tmp.replace(args.manifest)
    assert len(cases)==96


if __name__=='__main__':
    main()
