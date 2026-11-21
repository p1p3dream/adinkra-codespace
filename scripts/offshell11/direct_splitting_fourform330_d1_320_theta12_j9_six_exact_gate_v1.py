#!/usr/bin/env python3
"""Exact rational j9/j10 correction backsolves and one target dual."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import subprocess

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
CPP=ROOT/'scripts/offshell11/direct_splitting_fourform330_exact_square_solve_v1.cpp'
BIN=Path('/tmp/direct_splitting_exact_square_solve_v1')

def read(name):
    path=BASE/name;x=json.loads(path.read_text());assert x['passed'],name
    return x
def q(value):return Fraction(*value) if isinstance(value,list) else Fraction(value)
def pair(value):return [value.numerator,value.denominator]
def digest(path):return sha256(path.read_bytes()).hexdigest()

def source_columns(high):
    columns=[]
    for free in range(44,50):
        column=[]
        for grade in ('9','10'):
            block=high['responses'][grade]
            nonzero={i:(q(re),q(im)) for i,re,im
                     in block['nonzero_by_free'][str(free)]}
            for target in range(block['targets']):
                column.extend(nonzero.get(target,(Fraction(0),Fraction(0))))
        assert len(column)==156
        columns.append(column)
    return columns

def pivots_mod(columns,prime):
    basis={};pivot_columns=[]
    for j,col in enumerate(columns):
        vec=[v.numerator*pow(v.denominator,-1,prime)%prime for v in col]
        for p in sorted(basis):
            if vec[p]:
                a=vec[p];vec=[(x-a*y)%prime for x,y in zip(vec,basis[p])]
        p=next((i for i,x in enumerate(vec) if x),None)
        if p is not None:
            inv=pow(vec[p],-1,prime)
            basis[p]=[x*inv%prime for x in vec]
            pivot_columns.append(j)
    return list(basis),pivot_columns

def write_problem(path,matrix,rhs):
    n=len(matrix);m=len(rhs[0])
    assert len(rhs)==n and all(len(row)==n for row in matrix)
    with path.open('w') as out:
        out.write(f'{n} {m}\n')
        for row,values in zip(matrix,rhs):
            out.write('\t'.join(str(v) for v in row+values)+'\n')

def solve(input_path,output_path):
    if not BIN.exists():
        flags=subprocess.check_output(['pkg-config','--cflags','--libs','flint'],text=True).split()
        subprocess.run(['c++','-O2','-std=c++17',str(CPP),*flags,'-o',str(BIN)],check=True)
    subprocess.run([str(BIN),str(input_path),str(output_path)],check=True)
    lines=output_path.read_text().splitlines()
    n,m=map(int,lines[0].split())
    result=[[Fraction(value) for value in line.split()] for line in lines[1:]]
    assert len(result)==n and all(len(row)==m for row in result)
    return result

def main():
    coupled=read('theta12_j8_j9_j10_six_coupled_mod_v1.json')
    high=read('theta10_six_highgrade_momentum_v1.json')
    columns=[[q(v) for v in column[428:]]
             for column in coupled['highgrade_column_rows']]
    assert len(columns)==119 and all(len(column)==156 for column in columns)
    sources=source_columns(high)
    rows,cols=pivots_mod(columns,65521)
    assert len(rows)==len(cols)==76
    matrix=[[columns[j][i] for j in cols] for i in rows]
    rhs=[[source[i] for source in sources] for i in rows]
    input_path=BASE/'theta12_j9_six_exact_backsolve_input_v1.tsv'
    output_path=BASE/'theta12_j9_six_exact_backsolve_output_v1.tsv'
    write_problem(input_path,matrix,rhs)
    solution=solve(input_path,output_path)
    reconstructed=[]
    for s in range(6):
        reconstructed.append([sum(columns[col][i]*solution[j][s]
                                  for j,col in enumerate(cols))
                              for i in range(156)])
    residuals=[[a-b for a,b in zip(source,rebuild)]
               for source,rebuild in zip(sources,reconstructed)]
    assert all(not any(residual) for residual in residuals[:5])
    extra=next(i for i,v in enumerate(residuals[5]) if v)
    # Solve M^T y = (the chosen extra target row of pivot columns).
    transposed=[[matrix[j][i] for j in range(76)] for i in range(76)]
    dual_rhs=[[columns[col][extra]] for col in cols]
    dual_input=BASE/'theta12_j9_six_exact_dual_input_v1.tsv'
    dual_output=BASE/'theta12_j9_six_exact_dual_output_v1.tsv'
    write_problem(dual_input,transposed,dual_rhs)
    y=[row[0] for row in solve(dual_input,dual_output)]
    dual={extra:Fraction(1)}
    for row,value in zip(rows,y):dual[row]=dual.get(row,Fraction(0))-value
    dual={row:value for row,value in dual.items() if value}
    assert all(sum(dual.get(i,0)*column[i] for i in range(156))==0
               for column in columns)
    response=[sum(dual.get(i,0)*source[i] for i in range(156))
              for source in sources]
    assert response[:5]==[0]*5 and response[5]
    mutant=columns[0].copy();mutant[extra]+=1
    assert sum(dual.get(i,0)*mutant[i] for i in range(156))==1
    report={'schema':'strict330-theta12-j9-six-exact-gate-v1','passed':True,
            'scope':'At fixed chosen null momentum, five of six source-only selected-kernel representatives have exact theta12 k9/k10/k11 corrections solving complete invariant j9/j10 and selected j8 equations, while one rational target dual excludes free49 from this correction family. This is only a necessary selected first-lift gate; full j<=8 targets and j11 spill remain open.',
            'correction_channel_count':119,'highgrade_target_real_rows':156,
            'correction_pivot_count':76,'pivot_target_rows':rows,
            'pivot_correction_columns':cols,'extra_target_row':extra,
            'five_backsolve_correction_weights':[
                [[cols[j],pair(solution[j][s])] for j in range(76) if solution[j][s]]
                for s in range(5)],
            'five_exact_full_row_residuals_zero':True,
            'free49_residual_nonzero_count':sum(bool(x) for x in residuals[5]),
            'dual_sparse_rows':[[i,pair(v)] for i,v in sorted(dual.items())],
            'dual_correction_annihilation_count':119,
            'dual_source_responses':[pair(v) for v in response],
            'one_entry_mutation_dual_response':pair(Fraction(1)),
            'bindings':{str(path.relative_to(ROOT)):digest(path)
                        for path in (BASE/'theta12_j8_j9_j10_six_coupled_mod_v1.json',
                                     BASE/'theta10_six_highgrade_momentum_v1.json',
                                     CPP,input_path,output_path,dual_input,dual_output,
                                     Path(__file__))}}
    path=BASE/'theta12_j9_six_exact_gate_v1.json'
    path.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(path.relative_to(ROOT)),
                      'sha256':digest(path),'extra_row':extra,
                      'dual_support':len(dual),'free49_response':str(response[5])}))

if __name__=='__main__':main()
