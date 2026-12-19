#!/usr/bin/env python3
"""Independent H3(1430) character and mixed 37-coordinate span audit."""

import hashlib
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

import count_p04_invariant_channels as chars
from p04_aux_form_span_generic_independent_audit import rank

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results'
OLD=BASE/'direct_splitting_p04_aux_mixed_span_20261031/receipt.json'
H3=BASE/'direct_splitting_p04_aux_hook3_20261031/composition_receipt.json'
PROJECTOR=BASE/'direct_splitting_p04_aux_hook3_20261031/projector_receipt.json'
QUOT=ROOT/'docs/11d-offshell-work/P04/charge-channels-20261030/final-degree1-quotient.json'
REDUCED=ROOT/'docs/11d-offshell-work/P04/charge-channels-20261030/frozen-defect-multiplicity.json'
OUT=BASE/'direct_splitting_p04_aux_hook3_mixed_independent_20261031.json'
SOURCES={
 'form0':'direct_splitting_p04_aux_form0_composition_20261031',
 'form1':'direct_splitting_p04_aux_form1_composition_20261031',
 'form2':'direct_splitting_p04_aux55_composition_20261031',
 'form3':'direct_splitting_p04_aux165_composition_20261031',
 'form4':'direct_splitting_p04_aux330_composition_20261031',
 'form5':'direct_splitting_p04_aux_form5_composition_20261031',
 'hook65':'direct_splitting_p04_aux65_composition_20261031',
 'hook429':'direct_splitting_p04_aux429_composition_20261031',
 'hook1430':'direct_splitting_p04_aux_hook3_20261031',
}

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    h=chars.convolve(chars.exterior(1),chars.exterior(3))
    h.subtract(chars.exterior(2));h.subtract(chars.exterior(4))
    assert sum(h.values())==1430
    ext=[chars.exterior(k) for k in range(6)]
    x=sum(chars.invariant_dimension(chars.convolve(chars.convolve(h,ext[1]),ext[k])) for k in range(6))
    ybase=chars.convolve(chars.convolve(h,ext[1]),ext[1])
    y=sum(chars.invariant_dimension(chars.convolve(ybase,ext[k])) for k in range(6))
    assert (x,y)==(1,4)
    projector=json.loads(PROJECTOR.read_text())
    assert projector['passed'] and projector['rank']==3 and projector['integral_scale']==36
    assert all(projector['checks'][key]>0 for key in ('alternation','wedge','trace'))
    h3=json.loads(H3.read_text())
    assert h3['passed'] and h3['source_hom_dimension']==x and h3['return_hom_dimension']==y
    minor=[[Fraction(v) for v in row['values']] for row in h3['return_clifford_order_minor_rows']]
    assert len(minor)==4 and rank(minor)==4
    assert sum(group['holdout_rows'] for group in h3['groups'])==1500
    assert all(group['holdout_mismatches']==0 for group in h3['groups'])
    quotient=json.loads(QUOT.read_text());reduced=json.loads(REDUCED.read_text())
    widths=[g['unrestricted_hom_dimension'] for g in quotient['groups']]
    assert widths==[10,13,14]
    gauge=[];frozen=[Fraction(0)]*37;offset=0
    for width,qgroup,oldgroup in zip(widths,quotient['groups'],reduced['groups']):
        coeff=[Fraction(int(v),32) for v in qgroup['frozen_numerator_kernel_coordinates']]
        kernel=[[Fraction(v) for v in row] for row in qgroup['kernel_basis_in_37_map_coordinates']]
        frozen[offset:offset+width]=[sum(coeff[i]*kernel[i][j] for i in range(len(kernel))) for j in range(width)]
        for key in ('gauge_left_coordinates','gauge_right_coordinates'):
            row=[Fraction(0)]*37;row[offset:offset+width]=[Fraction(v) for v in oldgroup[key]];gauge.append(row)
        offset+=width
    assert rank(gauge)==6
    columns=[];bindings={}
    steps=[]
    for name,directory in SOURCES.items():
        path=BASE/directory/('composition_receipt.json' if name=='hook1430' else 'receipt.json')
        d=json.loads(path.read_text());assert d['passed']
        rows=[[Fraction(0)]*37 for _ in range(d['candidate_compositions'])]
        offset=0
        for width,group in zip(widths,d['groups']):
            assert group['unrestricted_dimension']==width
            for i,coordinate in enumerate(group['candidate_coordinates']):
                rows[i][offset:offset+width]=[Fraction(v) for v in coordinate]
            offset+=width
        before=rank(columns+gauge)
        columns+=rows
        steps.append([name,before,rank(columns+gauge)])
        bindings[str(path.relative_to(ROOT))]=sha(path)
    assert steps[-2][2]==36 and steps[-1][2]==37
    assert rank(columns+gauge)==rank(columns+gauge+[frozen])==37
    assert all(rank(columns+gauge,p)==37 for p in (65521,65519,65537))
    # The old unique separator detects a genuinely new H3 direction.
    old=json.loads(OLD.read_text())
    separator=[Fraction(v) for v in old['primitive_left_separator']]
    assert len(separator)==37
    assert any(sum(a*b for a,b in zip(separator,row)) for row in columns[-4:])
    result={
      'schema':'p04-aux-hook3-mixed-independent-audit-v1',
      'passed':True,
      'character_dimension':1430,
      'independent_Hom_dimensions':[x,y],
      'return_order_minor_rank':rank(minor),
      'projector_checks':projector['checks'],
      'mixed_rank_steps':steps,
      'candidate_plus_gauge_rank':37,
      'frozen_already_in_span':True,
      'old_separator_nonzero_on_H3':True,
      'three_prime_ranks':{str(p):rank(columns+gauge,p) for p in (65521,65519,65537)},
      'input_sha256':bindings|{str(PROJECTOR.relative_to(ROOT)):sha(PROJECTOR),str(QUOT.relative_to(ROOT)):sha(QUOT),str(REDUCED.relative_to(ROOT)):sha(REDUCED),str(OLD.relative_to(ROOT)):sha(OLD)},
      'scope':'Positive bounded degree01 linear-composition span only, conditional on exact Lorentz covariance of each basis map. It is not a full supercharge closure, gauge-compatible auxiliary presentation, or off-shell construction.',
    }
    OUT.write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
    print(OUT,sha(OUT))

if __name__=='__main__':main()
