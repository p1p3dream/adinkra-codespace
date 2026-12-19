#!/usr/bin/env python3
"""Exact highest basis for one vector-parent theta8 channel family."""
import argparse, hashlib, json, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_lowtype_highest_v1 as low

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
CHAR = BASE/'coupled_vector_320_theta8_character_v1.json'
EXPECTED = {(2,'scalar'):2, (3,'vector9'):6, (4,'scalar'):5}

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('grade',type=int,choices=(2,3,4))
    parser.add_argument('label',choices=('scalar','vector9'))
    args=parser.parse_args()
    key=(args.grade,args.label)
    assert key in EXPECTED
    out=BASE/f'coupled_vector_320_theta8_highest_k{args.grade}_{args.label}_v1.json'
    assert not out.exists()
    character=json.loads(CHAR.read_text())
    assert character['passed']
    count=character['theta8_by_radical_degree'][args.grade][
        'scalar_copies' if args.label=='scalar' else 'vector9_copies']
    assert count==EXPECTED[key]
    low.EXPECTED[8]={args.grade:{args.label:count}}
    result=low.solve(8,args.grade,args.label,low.TARGETS[args.label])
    assert result['multiplicity']==count
    result.update({
        'schema':'direct-splitting-coupled-vector-320-theta8-highest-v1',
        'passed':True,'degree':8,'radical_degree':args.grade,
        'external_type':args.label,
        'bindings':{str(p.relative_to(ROOT)):sha(p)
                    for p in (CHAR,Path(low.__file__),Path(__file__))},
        'boundary':'Exact abstract highest basis only. External vector transport, physical source image, row-covector response and coupled-parent lift remain separate.'
    })
    out.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),
                      'sha256':sha(out),'weight_columns':result['weight_columns'],
                      'raising_rows':result['raising_rows'],
                      'multiplicity':count,
                      'supports':[len(x) for x in result['basis']]}))

if __name__=='__main__':
    main()
