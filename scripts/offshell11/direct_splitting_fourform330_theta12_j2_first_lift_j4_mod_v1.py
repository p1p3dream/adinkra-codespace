#!/usr/bin/env python3
"""Two-prime whole j2 scalar gate through the j4 first-lift target."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import assemble,BASE
from direct_splitting_fourform330_theta12_j2_whole_j4_mod_gate_v1 import rank

OUT=BASE/'theta12_j2_first_lift_j4_mod_v1.json'
BRANCHES=(('36','36'),('84','84p'),('84','84n'),('126','126'))


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    joint,_,paths,source,correction=assemble()
    source_index={key:i for i,key in enumerate(source)}
    correction_index={key:i for i,key in enumerate(correction)}
    scalar=[Fraction(0)]*823
    for k in (2,3,4):
        for typ,branch in BRANCHES:
            path=BASE/f'theta12_j2_scalar_source_k{k}_{branch}_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            for copy,(re,im) in enumerate(data['scalar_pivot_values_rational_pairs']):
                assert Fraction(*im)==0
                scalar[source_index[k,typ,branch,copy]]=Fraction(*re)/2
    results=[]
    for prime in (65519,65521):
        def mod(value):
            if isinstance(value,Fraction):
                return value.numerator*pow(value.denominator,-1,prime)%prime
            return value%prime
        rows=[[mod(value) for value in row]+[0]*366 for row in joint]
        j4_symbol=[[0]*823 for _ in range(356)]
        for typ,branch in BRANCHES:
            for target_type,start,count in (('16',0,72),('128',144,106)):
                path=BASE/f'theta12_adjoint_k4_{branch}_j4_{target_type}.json'
                data=json.loads(path.read_text());paths.append(path)
                for copy,values in enumerate(data['projected_d0_values_rational_pairs']):
                    col=source_index[4,typ,branch,copy]
                    assert len(values)==count
                    for i,(re,im) in enumerate(values):
                        j4_symbol[start+2*i][col]=mod(Fraction(*re))
                        j4_symbol[start+2*i+1][col]=mod(Fraction(*im))
        col=457
        for typ,branch in BRANCHES:
            path=(BASE/f'theta12_k5_{branch}_mod_j4_image_v2.json' if prime==65521
                  else BASE/f'theta12_k5_{branch}_mod_j4_image_p{prime}_v1.json')
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['prime']==prime
            for image in data['image_columns_mod']:
                assert len(image)==356
                for i,value in enumerate(image):j4_symbol[i][col]=value
                col+=1
        assert col==640
        j4_lift=[[0]*823 for _ in range(356)]
        for target_type,start,count in (('16',0,72),('128',144,106)):
            for typ,branch in BRANCHES:
                path=BASE/f'theta12_momentum_all_k4_{branch}_j4_{target_type}_v1.json'
                data=json.loads(path.read_text());paths.append(path)
                for copy,values in enumerate(data['projected_momentum_values_rational_pairs']):
                    col=source_index[4,typ,branch,copy]
                    assert len(values)==count
                    for i,(re,im) in enumerate(values):
                        j4_lift[start+2*i][col]=mod(Fraction(*re))
                        j4_lift[start+2*i+1][col]=mod(Fraction(*im))
                path=BASE/f'theta14_correction_k4_{branch}_j4_{target_type}_v1.json'
                data=json.loads(path.read_text());paths.append(path)
                for copy,values in enumerate(data['projected_d0_values_rational_pairs']):
                    col=249+correction_index[4,typ,branch,copy]
                    assert len(values)==count
                    for i,(re,im) in enumerate(values):
                        j4_lift[start+2*i][col]=mod(Fraction(*re))
                        j4_lift[start+2*i+1][col]=mod(Fraction(*im))
        for typ,branch in BRANCHES:
            for target_type,start,count in (('16',0,72),('128',144,106)):
                path=BASE/f'theta14_correction_k5_{branch}_j4_{target_type}_compact_v1.json'
                data=json.loads(path.read_text());paths.append(path)
                assert data['passed'] and data['copies']==list(range({'36':34,'84':47,'126':55}[typ]))
                # A branch's two target blocks share the same column order.
                for copy,values in enumerate(data['projected_d0_values_rational_pairs']):
                    assert len(values)==count
                    branch_offset={'36':0,'84p':34,'84n':81,'126':128}[branch]
                    column=640+branch_offset+copy
                    for i,(re,im) in enumerate(values):
                        j4_lift[start+2*i][column]=mod(Fraction(*re))
                        j4_lift[start+2*i+1][column]=mod(Fraction(*im))
        rows.extend(j4_symbol);rows.extend(j4_lift)
        base=rank(rows,prime)
        augmented=rank([*rows,[mod(value) for value in scalar]],prime)
        results.append({'prime':prime,'source_columns':432,'correction_columns':391,
                        'symbol_real_rows':748,'first_lift_real_rows':660,
                        'joint_rank':base,'j2_scalar_augmented_rank':augmented})
    report={'schema':'direct-splitting-fourform330-theta12-j2-first-lift-j4-mod-v1',
            'passed':True,'two_prime_results':results,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Two-prime whole k0..5 source plus k1..5 correction necessary gate through j4 symbol and first lift. Not a characteristic-zero theorem or full lift; higher target grades omitted.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'results':results}))


if __name__=='__main__':main()
