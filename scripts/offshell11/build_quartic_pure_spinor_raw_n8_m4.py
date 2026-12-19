#!/usr/bin/env python3
"""Exact m=4 raw N=8 product columns, using harmonic-dual chart coordinates."""
from collections import defaultdict, deque
from functools import lru_cache
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
import json

from p06_grade24_h3_type768_highest_gate import spin_raise, sw
from p06_selector_n1_128_right128_total768_highest import exact_kernel

PRIMES = (65521, 65537)
LABELS = tuple(range(16))
WEIGHTS = tuple(sw(i) for i in LABELS)
LOWER = tuple({spin_raise(i, r): i for i in LABELS if spin_raise(i, r) is not None}
              for r in range(4))


@lru_cache(None)
def weight(m):
    return tuple(sum(WEIGHTS[i][j] for i in m) for j in range(4))


def clean(v):
    return {k:c for k,c in v.items() if c}


def sign(seq):
    return (-1)**sum(a>b for i,a in enumerate(seq) for b in seq[i+1:])


@lru_cache(None)
def action(m, root, kind, lowering):
    result = defaultdict(int)
    for j, i in enumerate(m):
        moved = LOWER[root].get(i) if lowering else spin_raise(i, root)
        if moved is None:
            continue
        word = m[:j] + (moved,) + m[j+1:]
        if kind == 'exterior' and len(set(word)) != len(word):
            continue
        result[tuple(sorted(word))] += sign(word) if kind == 'exterior' else 1
    return tuple(clean(result).items())


def step(v, root, kind, lowering=True):
    out = defaultdict(int)
    for m,c in v.items():
        for target,val in action(m,root,kind,lowering):
            out[target] += c*val
    return clean(out)


def highest(deg, kind, w):
    gen = combinations if kind == 'exterior' else combinations_with_replacement
    cols = [m for m in gen(LABELS,deg) if weight(m)==w]
    rows = defaultdict(dict)
    for i,m in enumerate(cols):
        for r in range(4):
            for target,c in action(m,r,kind,False):
                rows[r,target][i]=c
    rank,basis = exact_kernel(rows,len(cols))
    assert len(basis)==1 and rank==len(cols)-1
    vec = clean(dict(zip(cols,basis[0])))
    vec = {m:c if next(iter(vec.values()))>0 else -c for m,c in vec.items()}
    assert all(not step(vec,r,kind,False) for r in range(4))
    return vec, [len(cols),len(rows),rank]


def metric_signs():
    h = {0:1}
    queue = deque([0])
    while queue:
        i=queue.popleft()
        for root in range(4):
            if i not in LOWER[root]:
                continue
            j=LOWER[root][i]
            if j in h:
                assert h[j]==-h[i]
            else:
                h[j]=-h[i]
                queue.append(j)
    assert len(h)==16 and all(h[i]==h[15-i] for i in LABELS)
    for i in LABELS:
        for r in range(4):
            j=spin_raise(i,r)
            if j is not None:
                assert spin_raise(15-j,r)==15-i and h[j]==-h[i]
    return h


def harmonic(v, h):
    d=defaultdict(int)
    for m,c in v.items():
        for i,j in combinations(range(3),2):
            if m[i]+m[j]==15:
                k=3-i-j
                d[m[k]] += c*h[m[i]]
    return not clean(d)


def wedge(x,y):
    out=defaultdict(int)
    for a,ac in x.items():
        for b,bc in y.items():
            if len(set(a+b)) == len(a)+len(b):
                out[tuple(sorted(a+b))] += ac*bc*sign(a+b)
    return clean(out)


class Rank:
    def __init__(self,p):
        self.p=p
        self.by_weight=defaultdict(dict)

    def check(self,x,y,w):
        p = self.p
        a,b = clean({t:c%p for t,c in x.items()}),clean({t:c%p for t,c in y.items()})
        rows=self.by_weight[w]
        while a:
            hit=min(a)
            v=a[hit]
            if hit not in rows:
                inv=pow(v,-1,p)
                rows[hit]=({t:(k*inv)%p for t,k in a.items()},
                           {t:(k*inv)%p for t,k in b.items()})
                return True
            aa,bb=rows[hit]
            for dst,src in ((a,aa),(b,bb)):
                for t,c in src.items():
                    nxt=(dst.get(t,0)-v*c)%p
                    if nxt:
                        dst[t]=nxt
                    else:
                        dst.pop(t,None)
        assert not b, 'lowering relation inconsistent in target'
        return False


def lower_basis(x,y,dim):
    ranks=[Rank(p) for p in PRIMES]
    queue=deque([((),x,y)])
    taken=[]
    tests=0
    while queue:
        word,a,b=queue.popleft()
        if not a:
            assert not b
            continue
        w=weight(next(iter(a)))
        assert all(weight(m)==w for m in a) and all(weight(m)==w for m in b)
        checks=[r.check(a,b,w) for r in ranks]
        assert checks[0]==checks[1]
        tests+=1
        if not checks[0]:
            continue
        assert b
        taken.append((word,a,b))
        for r in range(4):
            queue.append((word+(r,),step(a,r,'symmetric'),step(b,r,'exterior')))
    assert len(taken)==dim,len(taken)
    return taken,tests


def subtract(dest, src, multiplier):
    for k,c in src.items():
        nxt=dest.get(k,0)-multiplier*c
        if nxt:
            dest[k]=nxt
        else:
            dest.pop(k,None)


def exact_dual_evaluation(paired_bases):
    rows=defaultdict(dict)
    for ni,basis in enumerate(paired_bases):
        for _,x,y in basis:
            r=rows[weight(next(iter(x)))]
            a={k:Fraction(c) for k,c in x.items()}
            b=[{},{}]
            b[ni]={k:Fraction(c) for k,c in y.items()}
            while a:
                j=min(a)
                v=a[j]
                if j not in r:
                    r[j]=({k:c/v for k,c in a.items()},
                          [{k:c/v for k,c in q.items()} for q in b])
                    break
                aa,bb=r[j]
                for dst,src in zip((a,*b),(aa,*bb)):
                    subtract(dst,src,v)
            else:
                raise AssertionError('harmonic-dual basis dependence')
    assert sum(len(x) for x in rows.values())==800
    return rows


def cube_evaluation(values, rows):
    value=defaultdict(lambda:defaultdict(int))
    for word in product(values,repeat=3):
        m=tuple(sorted(word))
        value[weight(m)][m]+=1
    outputs=[defaultdict(Fraction),defaultdict(Fraction)]
    for w,a in value.items():
        r=rows[w]
        while a:
            j=min(a)
            v=a[j]
            aa,bb=r[j]
            subtract(a,aa,v)
            for dst,src in zip(outputs,bb):
                subtract(dst,src,-v)
    return tuple(clean(q) for q in outputs)


def closure_checks(paired_bases, source):
    # b=1 is solely the radical differential of these b=0 columns.
    # Evaluate at three certified pure-spinor points. The mixed quadrics
    # transform as V9, whose doubled weights have L1 norm at most 2.
    rows=exact_dual_evaluation(paired_bases)
    probes=[
        ('84',(15,),6,(1,2,3,4,5,6,7,9,10,11,12,13,14,15)),
        ('44',(8,15),9,(0,1,2,3,4,5,6,8,9,10,11,12,13,15)),
        ('84',(2,15),6,(0,1,2,3,4,5,6,7,8,10,11,13,14,15)),
    ]
    records=[]
    witness=[]
    for ty,active,rr,mask in probes:
        assert all(i+j!=15 for i in active for j in active)
        assert 2*rr!=15
        mixed_norms=[sum(abs(u+v) for u,v in zip(WEIGHTS[i],WEIGHTS[rr]))
                     for i in active]
        assert min(mixed_norms)>2
        ops=cube_evaluation(active,rows)
        coeff=[wedge({(rr,):1},wedge(q,source[ty])).get(mask,Fraction(0))
               for q in ops]
        matrix_row=([coeff[0],0,coeff[1],0] if ty=='44'
                    else [0,coeff[0],0,coeff[1]])
        witness.append(matrix_row)
        records.append(dict(physical_type=ty,active_sum_labels=active,
                            radical_label=rr,output_wedge=mask,
                            mixed_weight_L1=mixed_norms,
                            row=[str(x) for x in matrix_row]))
    assert witness == [[0,2,0,0],[0,0,156,0],
                       [0,Fraction(6,5),0,Fraction(624,5)]]
    minor = witness[0][1]*witness[1][2]*witness[2][3]
    assert minor==Fraction(194688,5)
    assert minor != 0
    return dict(column_order=['672x44','672x84','128x44','128x84'],
                b=1,probe_rows=records,
                nonzero_minor_columns=[1,2,3],nonzero_minor=str(minor),
                scope='Closure obstruction only; no exact-image or dual row assumed.')


def entries(vec):
    return [[list(m),c] for m,c in sorted(vec.items())]


def main():
    metric=metric_signs()
    source = {}
    proof = {}
    for name,w in (('44',(4,0,0,0)),('84',(2,2,2,0))):
        source[name],proof[name]=highest(8,'exterior',w)
    operators={}
    columns={}
    paired_bases=[]
    for name,w,dim in (('672',(3,3,3,3),672),('128',(3,1,1,1),128)):
        a,p1=highest(3,'symmetric',w)
        b,p2=highest(5,'exterior',w)
        assert harmonic(a,metric)
        basis,checks=lower_basis(a,b,dim)
        assert all(harmonic(x,metric) for _,x,_ in basis)
        paired_bases.append(basis)
        operators[name]={
            'symmetric_highest':entries(a),'exterior_highest':entries(b),
            'highest_weight':w,'highest_panels_cols_rows_rank':[p1,p2],
            'basis_lowering_words':[word for word,_,_ in basis],
            'lowering_relation_checks_each_prime':checks,
            'harmonic_checks':len(basis),
        }
        for target,u in source.items():
            coords=[]
            for i,(_,_,v) in enumerate(basis):
                product=wedge(v,u)
                coords += [[i,list(m),c] for m,c in sorted(product.items())]
            columns[name+'x'+target]={'nonzero_coordinate_count':len(coords),
                                      'coordinates':coords}
    print(json.dumps({
        'schema':'raw-n8-m4-harmonic-dual-highest-active-columns-v1',
        'primes':PRIMES, 'metric_complement_signs':metric,
        'fusion_convention':'ordered radical wedge: exterior-five operator on the left of exterior-eight source; normalized highest active dual evaluation',
        'source_highest':{k:entries(v) for k,v in source.items()},
        'source_highest_panels_cols_rows_rank':proof,
        'operator_channels':operators,'product_columns':columns,
        'radical_closure':closure_checks(paired_bases,source),
        'scope':'Exact b=0 invariant columns and restricted m=4 closure veto at the split chart. No statement about cancellation with other slots.',
    },separators=(',',':')))


if __name__=='__main__':
    main()
