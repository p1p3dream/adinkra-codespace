#!/usr/bin/env python3
"""Exact quotient of six sources by all relaxed j7-j10 correction columns."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
CPP=ROOT/'scripts/offshell11/direct_splitting_fourform330_exact_square_solve_v1.cpp'
BIN=Path('/tmp/direct_splitting_exact_square_solve_v1')
sys.path.insert(0,str(Path(__file__).resolve().parent))

def read(name):
    path=BASE/name;x=json.loads(path.read_text());assert x['passed'],name
    return x
def q(x):return Fraction(*x) if isinstance(x,list) else Fraction(x)
def pair(x):return [x.numerator,x.denominator]
def digest(path):return sha256(path.read_bytes()).hexdigest()

def pivot_columns(columns,prime):
    basis={};selected=[]
    for col_index,column in enumerate(columns):
        vec=[x.numerator*pow(x.denominator,-1,prime)%prime for x in column]
        for p in sorted(basis):
            if vec[p]:
                a=vec[p];vec=[(x-a*y)%prime for x,y in zip(vec,basis[p])]
        p=next((i for i,x in enumerate(vec) if x),None)
        if p is not None:
            inv=pow(vec[p],-1,prime)
            basis[p]=[x*inv%prime for x in vec]
            selected.append(col_index)
    return list(basis),selected

def write_problem(path,matrix,rhs):
    n=len(matrix);m=len(rhs[0]);assert len(rhs)==n
    with path.open('w') as out:
        out.write(f'{n} {m}\n')
        for row,values in zip(matrix,rhs):
            assert len(row)==n and len(values)==m
            out.write('\t'.join(str(x) for x in row+values)+'\n')

def solve(input_path,output_path):
    if not BIN.exists():
        flags=subprocess.check_output(['pkg-config','--cflags','--libs','flint'],text=True).split()
        subprocess.run(['c++','-O2','-std=c++17',str(CPP),*flags,'-o',str(BIN)],check=True)
    subprocess.run([str(BIN),str(input_path),str(output_path)],check=True)
    lines=output_path.read_text().splitlines()
    n,m=map(int,lines[0].split())
    result=[[Fraction(v) for v in line.split()] for line in lines[1:]]
    assert len(result)==n and all(len(row)==m for row in result)
    return result

def residual_pivot_rows(columns):
    pivots={};selected=[]
    # Only six source columns, so exact row elimination is cheap.
    for row_index in range(len(columns[0])):
        vec=[column[row_index] for column in columns]
        for p in sorted(pivots):
            if vec[p]:
                a=vec[p];vec=[x-a*y for x,y in zip(vec,pivots[p])]
        p=next((i for i,x in enumerate(vec) if x),None)
        if p is not None:
            z=vec[p];pivots[p]=[x/z for x in vec]
            selected.append(row_index)
    return selected

def nullspace_six(rows):
    a=[row[:] for row in rows];rank=0;pivots=[]
    for c in range(6):
        i=next((i for i in range(rank,len(a)) if a[i][c]),None)
        if i is None:continue
        a[rank],a[i]=a[i],a[rank]
        z=a[rank][c];a[rank]=[v/z for v in a[rank]]
        for j in range(len(a)):
            if j!=rank and a[j][c]:
                z=a[j][c];a[j]=[v-z*w for v,w in zip(a[j],a[rank])]
        pivots.append(c);rank+=1
    out=[]
    for c in range(6):
        if c in pivots:continue
        vector=[Fraction(0)]*6;vector[c]=1
        for i,p in enumerate(pivots):vector[p]=-a[i][c]
        out.append(vector)
    return out

def main():
    assert shutil.disk_usage(ROOT).free>=15*2**30
    checkpoint=read('theta12_six_full_j7_j8_append_checkpoint_v1.json')
    old=read('theta12_j6_j8_fixed2_joint_matrix_v1.json')
    high=read('theta12_j8_j9_j10_six_coupled_mod_v1.json')
    extra=read('theta12_six_full_relaxed_complete_mod_v1.json')
    sources=read('theta12_j6_j8_whole38_joint_matrix_v1.json')
    defect=read('theta10_six_highgrade_momentum_v1.json')
    scalar=read('theta12_j6_j8_whole38_exact_selected_kernel_v1.json')
    old_columns=[[q(v) for v in col]+[q(v) for v in append]+[Fraction(0)]*156
                 for col,append in zip(old['nuisance_columns'],checkpoint['old_append'])]
    high_columns=[[q(v) for v in col[:428]]+[q(v) for v in append]+
                  [q(v) for v in col[428:]]
                  for col,append in zip(high['highgrade_column_rows'],checkpoint['high_append'])]
    missing=[[q(v) for v in col] for col in extra['new_missing_columns']]
    corrections=old_columns+high_columns+missing
    assert len(corrections)==513 and all(len(col)==1172 for col in corrections)
    low_source={int(label):[q(v) for v in col]
                for label,col in zip(sources['source_labels'],sources['source_columns'])}
    source_columns=[]
    for free,append in zip(range(44,50),checkpoint['six_append']):
        upper=[]
        for grade in ('9','10'):
            block=defect['responses'][grade]
            sparse={i:(q(re),q(im)) for i,re,im
                    in block['nonzero_by_free'][str(free)]}
            for i in range(block['targets']):upper.extend(sparse.get(i,(Fraction(0),Fraction(0))))
        source_columns.append(low_source[free]+[q(v) for v in append]+upper)
    assert all(len(col)==1172 for col in source_columns)
    rows,cols=pivot_columns(corrections,65521)
    assert len(rows)==len(cols)==420
    matrix=[[corrections[j][i] for j in cols] for i in rows]
    rhs=[[column[i] for column in source_columns] for i in rows]
    input_path=BASE/'theta12_six_relaxed_exact_backsolve_input_v1.tsv'
    output_path=BASE/'theta12_six_relaxed_exact_backsolve_output_v1.tsv'
    write_problem(input_path,matrix,rhs)
    print('EXACT INPUT',digest(input_path),'420x420+6',flush=True)
    solution=solve(input_path,output_path)
    print('EXACT SOLVE',digest(output_path),flush=True)
    residual=[]
    for source_index,column in enumerate(source_columns):
        combination=[sum(corrections[cols[j]][i]*solution[j][source_index]
                         for j in range(420)) for i in range(1172)]
        residual.append([x-y for x,y in zip(column,combination)])
    extra_rows=residual_pivot_rows(residual)
    assert len(extra_rows)==4
    kernel=nullspace_six([[col[i] for col in residual] for i in extra_rows])
    assert len(kernel)==2
    assert all(sum(weight*column[i] for weight,column in zip(v,residual))==0
               for v in kernel for i in range(1172))
    print('SOURCE QUOTIENT',len(extra_rows),'SURVIVORS',len(kernel),flush=True)
    # Each extra row gives a rational left separator after subtracting its
    # action on the correction pivot rows. Verify all 513 columns exactly.
    transposed=[[matrix[j][i] for j in range(420)] for i in range(420)]
    dual_rhs=[[corrections[cols[row]][r] for r in extra_rows]
              for row in range(420)]
    dual_input=BASE/'theta12_six_relaxed_exact_dual_input_v1.tsv'
    dual_output=BASE/'theta12_six_relaxed_exact_dual_output_v1.tsv'
    write_problem(dual_input,transposed,dual_rhs)
    dual_solution=solve(dual_input,dual_output)
    duals=[]
    for k,r in enumerate(extra_rows):
        dual={r:Fraction(1)}
        for i,value in zip(rows,[line[k] for line in dual_solution]):
            dual[i]=dual.get(i,Fraction(0))-value
        duals.append({i:value for i,value in dual.items() if value})
    for dual in duals:
        for col in corrections:
            assert sum(weight*col[i] for i,weight in dual.items())==0
    dual_source=[[sum(weight*col[i] for i,weight in dual.items())
                  for col in source_columns] for dual in duals]
    assert len(nullspace_six(dual_source))==2
    scalar_by_free={int(label):[q(v) for v in row]
                    for label,row in zip(scalar['free_source_labels'],
                                         scalar['j7_j8_scalar_responses'])}
    survivor_scalars=[[sum(weight*scalar_by_free[44+j][i]
                           for j,weight in enumerate(vector))
                       for i in range(4)] for vector in kernel]
    report={'schema':'strict330-six-full-relaxed-exact-quotient-v1','passed':True,
            'scope':'Exact characteristic-zero quotient for six selected source-only lines against 513 freely adjustable correction columns on selected j6 plus full invariant j7..j10 target rows. Four exact duals exclude four source directions even under this relaxation; two explicit source combinations lie in its correction image. Old266 compatibility and full other target grades are not imposed, so the two survivors are necessary only, not first lifts or physical fields.',
            'target_real_rows':1172,'correction_columns':513,
            'source_labels':list(range(44,50)),
            'correction_pivot_count':420,'pivot_target_rows':rows,
            'pivot_correction_columns':cols,
            'four_extra_target_rows':extra_rows,
            'survivor_source_vectors':[[pair(v) for v in col] for col in kernel],
            'survivor_j7_j8_scalar_rows':[[pair(v) for v in row]
                                           for row in survivor_scalars],
            'four_dual_sparse_rows':[[[i,pair(v)] for i,v in sorted(dual.items())]
                                     for dual in duals],
            'four_dual_source_responses':[[pair(v) for v in row]
                                          for row in dual_source],
            'dual_correction_zero_checks':4*513,
            'survivor_full_row_zero_checks':2*1172,
            'bindings':{str(path.relative_to(ROOT)):digest(path)
                        for path in (BASE/'theta12_six_full_j7_j8_append_checkpoint_v1.json',
                                     BASE/'theta12_j6_j8_fixed2_joint_matrix_v1.json',
                                     BASE/'theta12_j8_j9_j10_six_coupled_mod_v1.json',
                                     BASE/'theta12_six_full_relaxed_complete_mod_v1.json',
                                     BASE/'theta12_j6_j8_whole38_joint_matrix_v1.json',
                                     BASE/'theta10_six_highgrade_momentum_v1.json',
                                     BASE/'theta12_j6_j8_whole38_exact_selected_kernel_v1.json',
                                     CPP,input_path,output_path,dual_input,dual_output,
                                     Path(__file__))}}
    path=BASE/'theta12_six_full_relaxed_exact_quotient_v1.json'
    path.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(path.relative_to(ROOT)),
                      'sha256':digest(path),'dual_supports':[len(x) for x in duals],
                      'survivors':len(kernel),'scalar':[[str(v) for v in row]
                                                     for row in survivor_scalars]}))

if __name__=='__main__':main()
