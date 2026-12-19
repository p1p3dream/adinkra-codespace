#!/usr/bin/env python3
"""Independent assembly of the grade12 regular source Hom label table."""
from __future__ import annotations
import hashlib,itertools,json
from collections import Counter,defaultdict
from pathlib import Path
from p06_psi_q2_hom_inventory import VECTOR,add,decompose,sym_weights,tensor
from p06_curvature_fourform_grade26_hom_independent import fixture
ROOT=Path(__file__).resolve().parents[2];P=ROOT/'docs/11d-offshell-work/P06'
PRIMARY=P/'actual-image-curvature-fourform-grade12-regular-hom-inventory.json'
KOSZUL=P/'actual-image-curvature-fourform-koszul-finite-presentation.json'
OUT=P/'actual-image-curvature-fourform-grade12-regular-hom-independent-audit.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def source_character(k,m):
    if m<0:return {}
    vector=Counter(add(*(VECTOR[j] for j in subset)) for subset in itertools.combinations(range(11),k))
    harmonic=sym_weights(m)
    if m>=2:harmonic-=sym_weights(m-2)
    return decompose(tensor(vector,harmonic))
def main():
    primary=json.loads(PRIMARY.read_text());koszul=json.loads(KOSZUL.read_text())
    assert primary['passed'] and koszul['passed']
    primitive={}
    for q in range(1,10):
        chars=defaultdict(int)
        for k,sign in ((3,1),(2,-1),(1,1),(0,-1)):
            for label,mult in source_character(k,q-4+k).items():chars[label]+=sign*mult
        assert all(v>=0 for v in chars.values())
        primitive[q]={label:v for label,v in chars.items() if v}
    rows=[]
    for q in range(1,10):
        theta=12+2*q
        targets=fixture(max(theta,32-theta))
        for primitive_q in range(q,0,-2):
            s=(q-primitive_q)//2
            for label,source_mult in sorted(primitive[primitive_q].items()):
                target_mult=targets.get(label,0)
                if target_mult:
                    rows.append({'theta':theta,'momentum_degree':q,'s_power':s,
                                 'primitive_momentum_degree':primitive_q,
                                 'irrep':label,'source_multiplicity':source_mult,
                                 'target_multiplicity':target_mult,
                                 'hom_multiplicity':source_mult*target_mult})
    key=lambda x:(x['momentum_degree'],x['s_power'],x['irrep'])
    assert sorted(rows,key=key)==sorted(primary['complete_irrep_rows'],key=key)
    by_q={str(q):sum(r['hom_multiplicity'] for r in rows if r['momentum_degree']==q) for q in range(1,10)}
    assert by_q==primary['multiplicity_by_momentum_degree']
    assert sum(by_q.values())==29 and sum(r['hom_multiplicity'] for r in rows)==29
    assert len(rows)==19 and 29-primary['geometric_calibration_channels']==20
    # Independent scalar multiplicities from the graded Koszul presentation.
    primitive_scalar={(x['theta'],x['momentum_degree']):x['multiplicity']
                      for x in koszul['regular_G4_primitive_by_theta_and_momentum']}
    for q in range(1,10):
        theta=12+2*q
        count=sum(primitive_scalar.get((theta,p),0) for p in range(q,0,-2))
        assert count==by_q[str(q)]
    receipt={'schema':'p06-grade12-regular-hom-independent-audit-v1','passed':True,
             'source_dimension':29,'nongeometric_channels':20,'complete_irrep_rows':rows,
             'multiplicity_by_momentum_degree':by_q,
             'scope':'Independent source-character alternating Koszul assembly and target fixture pairing, cross-checked against the previously sealed graded Koszul scalar multiplicities. This uses the shared exact B5 Weyl decomposition engine; no nongeometric Clebsch payload, C_sigma or selector conclusion.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (PRIMARY,KOSZUL)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n');print(sha(OUT))
if __name__=='__main__':main()
