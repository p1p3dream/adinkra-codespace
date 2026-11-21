#!/usr/bin/env python3
"""Independent whole-source first-lift j1 scalar rowspace audit."""
from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta10_full_j0123_lift_kernel_independent_audit.json'

def sha(p):return sha256(p.read_bytes()).hexdigest()
def q(x):return Fraction(x[0],x[1])

def reduce_row(row,basis):
    work={i:v for i,v in enumerate(row) if v}
    for pivot in sorted(basis):
        c=work.get(pivot,0)
        if not c:continue
        for j,v in basis[pivot].items():
            z=work.get(j,0)-c*v
            if z:work[j]=z
            else:work.pop(j,None)
    if not work:return False
    pivot=min(work);scale=work[pivot]
    basis[pivot]={j:v/scale for j,v in work.items()}
    return True

def main():
    names=('theta10_full_j0123_lift_kernel.json','theta10_scalar_j01_rowspace.json',
           'theta12_necessary_j012_rank.json',
           'theta12_j0123_42term_joint_36_84p_84n_126.json')
    paths=[BASE/n for n in names]
    prod,prior,low,joint=[json.loads(p.read_text()) for p in paths]
    assert all(d['passed'] for d in (prod,prior,low,joint))
    labels=[tuple(x) for x in prior['source_labels']]
    assert len(labels)==650 and len(set(labels))==650
    index={label:i for i,label in enumerate(labels)}
    # Rebuild the complete p=0 matrix from sector adjoints, rather than read
    # the producer's rank, pivots, or null vectors.
    p0_rows=[]
    for j in range(10):
        for typ in ('16','128'):
            pair_name=(f'theta9_target_pair_j{j}_{typ}_low.json' if j<3 or j>5
                       else f'theta9_pair_j{j}_{typ}_sector_v2.json')
            if j==3 and typ=='128' and not (BASE/pair_name).exists():
                pair_name='theta9_pair_j3_128.json'
            path=BASE/pair_name;d=json.loads(path.read_text());paths.append(path)
            n=d['paired_invariant_target_dimension']
            rows=[[Fraction(0)]*650 for _ in range(2*n)]
            for k in (j,j+1):
                for ext,branch in sorted({(e,b) for degree,e,b,copy in labels if degree==k}):
                    path=BASE/f'theta10_adjoint_k{k}_{branch}_j{j}_{typ}.json'
                    x=json.loads(path.read_text());paths.append(path)
                    for local,copy in enumerate(x['copies']):
                        col=index[k,ext,branch,copy]
                        for t,(re,im) in enumerate(x['projected_d0_values_rational_pairs'][local]):
                            rows[2*t][col]=q(re);rows[2*t+1][col]=q(im)
            p0_rows+=rows
    assert len(p0_rows)==1320
    basis={}
    for row in p0_rows:reduce_row(row,basis)
    assert len(basis)==597
    free=[i for i in range(650) if i not in basis]
    assert len(free)==53 and free==prod['kernel_free_columns']
    kernel=[]
    for col in free:
        v=[Fraction(0)]*650;v[col]=1
        for pivot in sorted(basis,reverse=True):
            v[pivot]=-sum(c*v[j] for j,c in basis[pivot].items() if j!=pivot)
        assert all(sum(a*b for a,b in zip(row,v))==0 for row in p0_rows)
        kernel.append(v)
    # Independently reconstruct 249 theta12 columns on j0..3.
    corr_labels=[tuple(x) for x in joint['source_labels']]
    assert len(corr_labels)==249 and len(set(corr_labels))==249
    low_rows=[[q(x) for x in row] for row in low['matrix_rows']]
    assert len(low_rows)==160 and all(len(r)==120 for r in low_rows)
    corr=[[low_rows[r][c] if c<120 else Fraction(0) for r in range(160)]
          +[Fraction(0)]*232 for c in range(249)]
    for c,(k,ext,branch,copy) in enumerate(corr_labels):
        if k<3:continue
        for typ,offset in (('16',0),('128',48)):
            path=BASE/f'theta12_adjoint_k{k}_{branch}_j3_{typ}.json'
            x=json.loads(path.read_text());paths.append(path)
            for t,(re,im) in enumerate(x['projected_d0_values_rational_pairs'][copy]):
                corr[c][160+2*(offset+t)]=q(re)
                corr[c][160+2*(offset+t)+1]=q(im)
    target_labels=[tuple(x) for x in low['target_row_labels']]
    assert len(target_labels)==160
    row_index={name:i for i,name in enumerate(target_labels)}
    momentum=[[Fraction(0)]*392 for _ in range(650)]
    for k in range(4):
        for ext,branch in sorted({(e,b) for degree,e,b,copy in labels if degree==k}):
            for typ,offset in (('16',0),('128',48)):
                path=BASE/f'theta10_momentum_pullback_k{k}_{branch}_j{k}_{typ}.json'
                if not path.exists():continue
                x=json.loads(path.read_text());paths.append(path)
                for local,copy in enumerate(x['copies']):
                    c=index[k,ext,branch,copy]
                    for t,(re,im) in enumerate(x['projected_momentum_values_rational_pairs'][local]):
                        if k<3:
                            momentum[c][row_index[k,typ,t,'re']]=q(re)
                            momentum[c][row_index[k,typ,t,'im']]=q(im)
                        else:
                            momentum[c][160+2*(offset+t)]=q(re)
                            momentum[c][160+2*(offset+t)+1]=q(im)
    km=[]
    for vec in kernel:
        out=[Fraction(0)]*392
        for c,weight in enumerate(vec):
            if not weight or labels[c][0]>3:continue
            for r,v in enumerate(momentum[c]):
                if v:out[r]+=weight*v
        km.append(out)
    scalar=[Fraction(0)]*650
    for c,v in prior['scalar_j1_nonzero_columns']:scalar[c]=Fraction(v)
    scalar_kernel=[sum(a*b for a,b in zip(scalar,vec)) for vec in kernel]
    assert [[v.numerator,v.denominator] for v in scalar_kernel]==prod['scalar_on_kernel']
    fixed=[Fraction(0)]*650
    for c,n,d in prior['scalar_j1_normalized_kernel_witness']['support']:fixed[c]=Fraction(n,d)
    assert sum(fixed[c]*scalar[c] for c in range(650))==1
    assert [sum(fixed[f]*kernel[t][c] for t,f in enumerate(free)) for c in range(650)]==fixed
    fixed_momentum=[sum(fixed[c]*momentum[c][r] for c in range(650)) for r in range(392)]
    expected=[Fraction(0)]*392
    for r,v in joint['defect_nonzero_rows']:expected[r]=q(v)
    assert fixed_momentum==expected
    # Dual rowspace test: scalar vanishes on ker([correction|momentum(K)])
    # iff its row lies in the rowspace of the 392 x 302 matrix.
    columns=[*corr,*km]
    combined_rows=[[col[r] for col in columns] for r in range(392)]
    echelon={}
    for row in combined_rows:reduce_row(row,echelon)
    assert len(echelon)==188
    scalar_row=[Fraction(0)]*249+scalar_kernel
    assert reduce_row(scalar_row,echelon) is False
    # Rank of the correction submap separately, with a different orientation.
    cbasis={}
    for r in range(392):reduce_row([col[r] for col in corr],cbasis)
    assert len(cbasis)==185
    assert len(echelon)-len(cbasis)==3
    assert 53-3==50
    receipt={'schema':'direct-splitting-fourform330-theta10-full-j0123-independent-audit-v1',
             'passed':True,'p0_rows':1320,'p0_columns':650,'p0_rank':597,
             'p0_kernel_dimension':53,'theta12_columns':249,'target_real_rows':392,
             'correction_rank':185,'combined_rank':188,'momentum_relations':50,
             'scalar_j1_rank_increment':0,'fixed_42term_recovered':True,
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in set(paths)},
             'scope':'Complete theta10 invariant p0 kernel against theta12 k0..4 correction on j0..3; j1 scalar vanishes on every first-lift-compatible relation. Other scalar grades, j4+ physical equality, and generic-null transfer are not claimed.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),len(echelon))

if __name__=='__main__':main()
