#!/usr/bin/env python3
"""Two-prime j4 zero-symbol triage of the selected theta12 j2 survivor."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_d1_320_theta12_k5_mod_j4_preflight import rank

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta12_j2_selected_j4_mod_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def q(pair):return Fraction(*pair)


def main():
    witness_path=BASE/'theta12_j2_selected_survivor_v1.json'
    witness=json.loads(witness_path.read_text())
    assert witness['passed']
    terms=[(label,q(pair)) for label,pair in witness['source_support'] if label[0]==4]
    assert len(terms)==31
    residual=[Fraction(0)]*356
    paths={witness_path}
    for (_,_,branch,copy),factor in terms:
        for target_type,start,count in (('16',0,72),('128',144,106)):
            path=BASE/f'theta12_adjoint_k4_{branch}_j4_{target_type}.json'
            data=json.loads(path.read_text());paths.add(path)
            values=data['projected_d0_values_rational_pairs'][copy]
            assert len(values)==count
            for i,(re,im) in enumerate(values):
                residual[start+2*i]+=factor*q(re)
                residual[start+2*i+1]+=factor*q(im)
    assert sum(bool(x) for x in residual)==36
    results=[]
    for prime in (65519,65521):
        vector=[x.numerator*pow(x.denominator,-1,prime)%prime for x in residual]
        columns=[]
        for branch in ('36','84p','84n','126'):
            path=(BASE/f'theta12_k5_{branch}_mod_j4_image_v2.json' if prime==65521
                  else BASE/f'theta12_k5_{branch}_mod_j4_image_p{prime}_v1.json')
            data=json.loads(path.read_text());paths.add(path)
            assert data['passed'] and data['prime']==prime
            columns+=data['image_columns_mod']
        assert len(columns)==183
        base=rank(columns,prime);augmented=rank([*columns,vector],prime)
        results.append({'prime':prime,'k5_source_columns':len(columns),
                        'k5_j4_rank':base,'with_selected_residual_rank':augmented})
    assert all(x['k5_j4_rank']==135 and x['with_selected_residual_rank']==136
               for x in results)
    report={'schema':'direct-splitting-fourform330-theta12-j2-selected-j4-mod-v1',
            'passed':True,'selected_source_terms':len(witness['source_support']),
            'selected_k4_source_terms':len(terms),'j4_nonzero_real_rows':36,
            'j4_real_rows':356,'two_prime_results':results,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in paths},
            'boundary':'Two-prime triage kills this selected 77-term source modulo the k5 j4 image, but modular nonmembership alone is not a characteristic-zero obstruction without exact rank control. Other selected-gate survivors remain untested.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'results':results}))


if __name__=='__main__':main()
