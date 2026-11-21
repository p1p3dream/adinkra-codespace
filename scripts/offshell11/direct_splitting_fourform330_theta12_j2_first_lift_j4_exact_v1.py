#!/usr/bin/env python3
"""Exact j2 scalar row identity through the theta13 j4 first-lift gate."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import assemble,BASE

OUT=BASE/'theta12_j2_first_lift_j4_exact_v1.json'
MOD=BASE/'theta12_j2_first_lift_j4_mod_v1.json'
BRANCHES=(('36','36'),('84','84p'),('84','84n'),('126','126'))
OFFSETS={'36':0,'84p':34,'84n':81,'126':128}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def q(pair):return Fraction(*pair)


def assemble_exact():
    joint,_,paths,source,correction=assemble()
    source_index={key:i for i,key in enumerate(source)}
    correction_index={key:i for i,key in enumerate(correction)}
    scalar=[Fraction(0)]*823
    for k in (2,3,4):
        for typ,branch in BRANCHES:
            path=BASE/f'theta12_j2_scalar_source_k{k}_{branch}_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            for copy,(re,im) in enumerate(data['scalar_pivot_values_rational_pairs']):
                assert q(im)==0
                scalar[source_index[k,typ,branch,copy]]=q(re)/2
    rows=[row+[Fraction(0)]*366 for row in joint]
    symbol=[[Fraction(0)]*823 for _ in range(356)]
    for typ,branch in BRANCHES:
        for target_type,start,count in (('16',0,72),('128',144,106)):
            path=BASE/f'theta12_adjoint_k4_{branch}_j4_{target_type}.json'
            data=json.loads(path.read_text());paths.append(path)
            for copy,values in enumerate(data['projected_d0_values_rational_pairs']):
                col=source_index[4,typ,branch,copy]
                assert len(values)==count
                for i,(re,im) in enumerate(values):
                    symbol[start+2*i][col]=q(re)
                    symbol[start+2*i+1][col]=q(im)
    for typ,branch in BRANCHES:
        for target_type,start,count in (('16',0,72),('128',144,106)):
            path=BASE/f'theta12_adjoint_k5_{branch}_j4_{target_type}_compact_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and len(data['projected_d0_values_rational_pairs'])=={'36':34,'84':47,'126':55}[typ]
            for copy,values in enumerate(data['projected_d0_values_rational_pairs']):
                col=457+OFFSETS[branch]+copy
                assert len(values)==count
                for i,(re,im) in enumerate(values):
                    symbol[start+2*i][col]=q(re)
                    symbol[start+2*i+1][col]=q(im)
    lift=[[Fraction(0)]*823 for _ in range(356)]
    for target_type,start,count in (('16',0,72),('128',144,106)):
        for typ,branch in BRANCHES:
            path=BASE/f'theta12_momentum_all_k4_{branch}_j4_{target_type}_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            for copy,values in enumerate(data['projected_momentum_values_rational_pairs']):
                col=source_index[4,typ,branch,copy]
                assert len(values)==count
                for i,(re,im) in enumerate(values):
                    lift[start+2*i][col]=q(re)
                    lift[start+2*i+1][col]=q(im)
            path=BASE/f'theta14_correction_k4_{branch}_j4_{target_type}_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            for copy,values in enumerate(data['projected_d0_values_rational_pairs']):
                col=249+correction_index[4,typ,branch,copy]
                assert len(values)==count
                for i,(re,im) in enumerate(values):
                    lift[start+2*i][col]=q(re)
                    lift[start+2*i+1][col]=q(im)
            path=BASE/f'theta14_correction_k5_{branch}_j4_{target_type}_compact_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            for copy,values in enumerate(data['projected_d0_values_rational_pairs']):
                col=640+OFFSETS[branch]+copy
                assert len(values)==count
                for i,(re,im) in enumerate(values):
                    lift[start+2*i][col]=q(re)
                    lift[start+2*i+1][col]=q(im)
    rows.extend(symbol);rows.extend(lift)
    assert len(rows)==1408 and all(len(row)==823 for row in rows)
    return rows,scalar,paths


def subtract(work,old,factor):
    for i,value in old.items():
        new=work.get(i,0)-factor*value
        if new:work[i]=new
        else:work.pop(i,None)


def modular_pivot_rows(rows,prime):
    pivots={};selected=[]
    for rowid,row in enumerate(rows):
        remaining={i:value.numerator*pow(value.denominator,-1,prime)%prime
                   for i,value in enumerate(row) if value}
        while remaining:
            lead=min(remaining);old=pivots.get(lead)
            if old is None:
                inverse=pow(remaining[lead],-1,prime)
                pivots[lead]={i:value*inverse%prime for i,value in remaining.items()}
                selected.append(rowid)
                break
            factor=remaining[lead]
            for i,value in old.items():
                new=(remaining.get(i,0)-factor*value)%prime
                if new:remaining[i]=new
                else:remaining.pop(i,None)
    return selected


def main():
    rows,scalar,paths=assemble_exact()
    mod=json.loads(MOD.read_text())
    assert mod['passed'] and all(x['joint_rank']==659 and
                                 x['j2_scalar_augmented_rank']==659
                                 for x in mod['two_prime_results'])
    selected=modular_pivot_rows(rows,65521)
    assert len(selected)==659
    pivots={}
    for rowid in selected:
        remaining={i:value for i,value in enumerate(rows[rowid]) if value}
        expression={rowid:Fraction(1)}
        while remaining:
            lead=min(remaining);entry=pivots.get(lead)
            if entry is None:
                scale=remaining[lead]
                pivots[lead]=({i:value/scale for i,value in remaining.items()},
                              {i:value/scale for i,value in expression.items()})
                break
            old,owner=entry;factor=remaining[lead]
            subtract(remaining,old,factor);subtract(expression,owner,factor)
        else:raise AssertionError('selected row lost exact rank')
    assert len(pivots)==659
    remaining={i:value for i,value in enumerate(scalar) if value}
    expression={1408:Fraction(1)}
    while remaining:
        lead=min(remaining)
        old,owner=pivots[lead];factor=remaining[lead]
        subtract(remaining,old,factor);subtract(expression,owner,factor)
    assert expression.pop(1408)==1
    relation={i:-value for i,value in expression.items() if value}
    assert relation
    assert all(sum(value*rows[i][col] for i,value in relation.items())==scalar[col]
               for col in range(823))
    identity=[{'row':i,'numerator':value.numerator,'denominator':value.denominator}
              for i,value in sorted(relation.items())]
    report={'schema':'direct-splitting-fourform330-theta12-j2-first-lift-j4-exact-v1',
            'passed':True,'source_columns':432,'correction_columns':391,
            'symbol_real_rows':748,'first_lift_real_rows':660,
            'two_prime_rank_lower_bound':659,'exact_independent_pivot_rows':659,
            'j2_scalar_row_identity':identity,'identity_support':len(identity),
            'all_823_columns_exact_residual_zero':True,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set([*paths,MOD])},
            'boundary':'Exact j2 scalar-zero row identity for the complete necessary k0..5 source plus k1..5 correction gate through j4 symbol/first lift. Higher grades cannot affect these selected rows or the j2 scalar. Other scalar grades and parents remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'pivot_rows':len(selected),'identity_support':len(identity)}))


if __name__=='__main__':main()
