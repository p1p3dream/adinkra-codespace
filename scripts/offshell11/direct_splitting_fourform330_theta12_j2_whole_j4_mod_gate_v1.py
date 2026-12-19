#!/usr/bin/env python3
"""Two-prime whole-source j2 scalar triage after the j4 symbol block."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import assemble,BASE

OUT=BASE/'theta12_j2_whole_j4_mod_gate_v1.json'
BRANCHES=(('36','36'),('84','84p'),('84','84n'),('126','126'))


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(rows,prime):
    pivots={}
    for row in rows:
        remaining={i:value for i,value in enumerate(row) if value}
        while remaining:
            lead=min(remaining);old=pivots.get(lead)
            if old is None:
                inverse=pow(remaining[lead],-1,prime)
                pivots[lead]={i:value*inverse%prime for i,value in remaining.items()}
                break
            factor=remaining[lead]
            for i,value in old.items():
                new=(remaining.get(i,0)-factor*value)%prime
                if new:remaining[i]=new
                else:remaining.pop(i,None)
    return len(pivots)


def main():
    joint,_,paths,source,correction=assemble()
    source_index={key:i for i,key in enumerate(source)}
    scalar=[Fraction(0)]*640
    for k in (2,3,4):
        for typ,branch in BRANCHES:
            path=BASE/f'theta12_j2_scalar_source_k{k}_{branch}_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['physical_pivot_value']==[2,0]
            for copy,(re,im) in enumerate(data['scalar_pivot_values_rational_pairs']):
                assert Fraction(*im)==0
                scalar[source_index[k,typ,branch,copy]]=Fraction(*re)/2
    results=[]
    for prime in (65519,65521):
        def mod(value):
            if isinstance(value,Fraction):
                return value.numerator*pow(value.denominator,-1,prime)%prime
            return value%prime
        rows=[[mod(value) for value in row]+[0]*183 for row in joint]
        j4=[[0]*640 for _ in range(356)]
        for typ,branch in BRANCHES:
            for target_type,start,count in (('16',0,72),('128',144,106)):
                path=BASE/f'theta12_adjoint_k4_{branch}_j4_{target_type}.json'
                data=json.loads(path.read_text());paths.append(path)
                assert data['passed']
                for copy,values in enumerate(data['projected_d0_values_rational_pairs']):
                    col=source_index[4,typ,branch,copy]
                    assert len(values)==count
                    for i,(re,im) in enumerate(values):
                        j4[start+2*i][col]=mod(Fraction(*re))
                        j4[start+2*i+1][col]=mod(Fraction(*im))
        col=457
        for typ,branch in BRANCHES:
            path=(BASE/f'theta12_k5_{branch}_mod_j4_image_v2.json' if prime==65521
                  else BASE/f'theta12_k5_{branch}_mod_j4_image_p{prime}_v1.json')
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['prime']==prime
            assert len(data['image_columns_mod'])=={'36':34,'84':47,'126':55}[typ]
            for image in data['image_columns_mod']:
                assert len(image)==356
                for i,value in enumerate(image):j4[i][col]=value
                col+=1
        assert col==640
        rows+=j4
        base=rank(rows,prime)
        augmented=rank([*rows,[mod(value) for value in scalar]],prime)
        results.append({'prime':prime,'source_columns':432,'correction_columns':208,
                        'symbol_real_rows':748,'first_lift_real_rows':304,
                        'joint_rank':base,'j2_scalar_augmented_rank':augmented})
    assert all(x['joint_rank']==495 and x['j2_scalar_augmented_rank']==496 for x in results)
    report={'schema':'direct-splitting-fourform330-theta12-j2-whole-j4-mod-gate-v1',
            'passed':True,'two_prime_results':results,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Two-prime necessary-gate triage only. A j2 scalar direction survives after the full j4 symbol block modulo both primes, but no exact characteristic-zero survivor or first lift is certified. The theta13 j4 first-lift rows and theta14 k5 corrections remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'results':results}))


if __name__=='__main__':main()
