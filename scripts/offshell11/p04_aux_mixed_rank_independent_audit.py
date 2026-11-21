#!/usr/bin/env python3
"""Independent exact mixed-auxiliary span check in P04's 37 coordinates."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p04_aux_form_span_generic_independent_audit import rank

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results'
QUOT=ROOT/'docs/11d-offshell-work/P04/charge-channels-20261030/final-degree1-quotient.json'
REDUCED=ROOT/'docs/11d-offshell-work/P04/charge-channels-20261030/frozen-defect-multiplicity.json'
OUT=BASE/'direct_splitting_p04_aux_mixed_independent_20261031.json'
DIRECT=BASE/'direct_splitting_p04_aux_mixed_span_20261031/receipt.json'
SOURCES={
    'form0':'direct_splitting_p04_aux_form0_composition_20261031',
    'form1':'direct_splitting_p04_aux_form1_composition_20261031',
    'form2':'direct_splitting_p04_aux55_composition_20261031',
    'form3':'direct_splitting_p04_aux165_composition_20261031',
    'form4':'direct_splitting_p04_aux330_composition_20261031',
    'form5':'direct_splitting_p04_aux_form5_composition_20261031',
    'hook65':'direct_splitting_p04_aux65_composition_20261031',
    'hook429':'direct_splitting_p04_aux429_composition_20261031',
}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    quotient=json.loads(QUOT.read_text())
    reduced=json.loads(REDUCED.read_text())
    widths=[x['unrestricted_hom_dimension'] for x in quotient['groups']]
    assert widths==[10,13,14] and sum(widths)==37
    gauge=[];frozen=[Fraction(0)]*37
    offset=0
    for width,qgroup,oldgroup in zip(widths,quotient['groups'],reduced['groups']):
        coords=[Fraction(int(x),32) for x in qgroup['frozen_numerator_kernel_coordinates']]
        kernel=[[Fraction(x) for x in row] for row in qgroup['kernel_basis_in_37_map_coordinates']]
        frozen[offset:offset+width]=[sum(coords[i]*kernel[i][j] for i in range(len(kernel))) for j in range(width)]
        for key in ('gauge_left_coordinates','gauge_right_coordinates'):
            row=[Fraction(0)]*37
            row[offset:offset+width]=[Fraction(x) for x in oldgroup[key]]
            gauge.append(row)
        offset+=width
    assert rank(gauge)==6
    candidates=[];source_hashes={}
    per_type={}
    for name,directory in SOURCES.items():
        path=BASE/directory/'receipt.json'
        receipt=json.loads(path.read_text())
        assert receipt['passed'] and len(receipt['groups'])==3
        source_hashes[str(path.relative_to(ROOT))]=sha(path)
        start=len(candidates)
        rows=[[Fraction(0)]*37 for _ in range(receipt['candidate_compositions'])]
        offset=0
        for width,group in zip(widths,receipt['groups']):
            assert group['unrestricted_dimension']==width
            assert len(group['candidate_coordinates'])==len(rows)
            for i,coords in enumerate(group['candidate_coordinates']):
                assert len(coords)==width
                rows[i][offset:offset+width]=[Fraction(v) for v in coords]
            offset+=width
        candidates+=rows
        per_type[name]={
            'candidate_count':len(rows),
            'candidate_rank':rank(rows),
            'with_gauge_rank':rank(rows+gauge),
            'with_frozen_rank':rank(rows+gauge+[frozen]),
        }
        assert len(candidates)==start+len(rows)
    exact={
        'candidate_count':len(candidates),
        'candidate_rank':rank(candidates),
        'gauge_rank':rank(gauge),
        'candidate_plus_gauge_rank':rank(candidates+gauge),
        'with_frozen_rank':rank(candidates+gauge+[frozen]),
    }
    modular={str(p):[rank(candidates+gauge,p),rank(candidates+gauge+[frozen],p)]
             for p in (65521,65519,65537)}
    assert exact['candidate_plus_gauge_rank']==36
    assert exact['with_frozen_rank']==37
    assert all(v==[36,37] for v in modular.values())
    direct=json.loads(DIRECT.read_text())
    separator=[Fraction(x) for x in direct['primitive_left_separator']]
    assert len(separator)==37
    assert all(sum(x*y for x,y in zip(separator,row))==0 for row in candidates+gauge)
    separator_value=sum(x*y for x,y in zip(separator,frozen))
    assert separator_value==Fraction(-27)==Fraction(direct['separator_on_frozen'])
    assert separator[direct['mutation_index']]==direct['mutation_separator_delta']==1
    result={
        'schema':'p04-aux-mixed-rank-independent-audit-v1',
        'passed':True,
        'sources':per_type,
        'exact':exact,
        'three_prime':modular,
        'separator_on_frozen':str(separator_value),
        'separator_mutation_delta':str(separator[direct['mutation_index']]),
        'input_sha256':source_hashes|{str(QUOT.relative_to(ROOT)):sha(QUOT),str(REDUCED.relative_to(ROOT)):sha(REDUCED),str(DIRECT.relative_to(ROOT)):sha(DIRECT)},
        'scope':'Exact cross-type 37-coordinate span on eight tested auxiliary modules. Typed Lorentz covariance and complete Hom basis for each module are separate premises; not full supersymmetry closure or an off-shell construction.',
    }
    OUT.write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
    print(OUT,sha(OUT))


if __name__=='__main__':main()
