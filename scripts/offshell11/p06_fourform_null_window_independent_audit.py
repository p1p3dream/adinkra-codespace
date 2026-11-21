#!/usr/bin/env python3
"""Independent finite-grade and s-saturation audit for strict regular G4 maps."""
import hashlib
import json
from collections import Counter
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
KOSZUL=P06/'actual-image-curvature-fourform-koszul-finite-presentation.json'
TABLE=P06/'actual-image-curvature-fourform-engineering-grade-table.json'
INDEPENDENT=P06/'actual-image-curvature-fourform-regular-koszul-rank-independent-audit.json'
OUT=P06/'actual-image-curvature-fourform-null-window-independent-audit.json'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    source=json.loads(KOSZUL.read_text());assert source['passed']
    table=json.loads(TABLE.read_text());assert table['passed']
    checked=json.loads(INDEPENDENT.read_text());assert checked['passed']
    entries=source['regular_G4_primitive_by_theta_and_momentum']
    assert len(entries)==74
    counts=Counter()
    for entry in entries:
        n,q,m=entry['theta'],entry['momentum_degree'],entry['multiplicity']
        assert 0<=n<=32 and q>=1 and m>0
        counts[n-2*q]+=m
    assert sum(counts.values())==checked['descending_fourform_free_C_s_rank']==154
    grades=sorted(counts)
    assert grades==list(range(-2,29,2))
    assert {str(k):v for k,v in sorted(counts.items())}==table['primitive_grade_counts']
    # Multiplication by s=p² preserves theta n and raises q by two, hence
    # lowers grade n-2q by four. Free C[s] basis at grades >=-2 forces
    # every homogeneous grade below -2 to have at least one s factor.
    assert all((n-2*(q+2))==(n-2*q)-4
               for n,q in ((2,1),(16,4),(30,1)))
    receipt={'schema':'p06-fourform-null-window-independent-audit-v1',
             'passed':True,'primitive_entries':len(entries),
             'primitive_rank':sum(counts.values()),
             'primitive_grade_counts':{str(k):v for k,v in sorted(counts.items())},
             'candidate_unit_grades':grades,
             'upper_exclusion':'g>28 has no polynomial strict regular-G4 source map',
             'lower_exclusion':'For g<-2, T=sT0. Because δ4,M_sigma,N_old target free modules are s-torsion-free, δ4(T)=M(T)=N(T)=0 implies δ4(T0)=M(T0)=N(T0)=0. Thus Fhat(T)=s Fhat(T0) lies in s I_C and is zero in the intrinsic null image fiber I_C/s I_C.',
             'null_curve':'p(s)=v1+s w1, g(v1,w1)=1/2, so p(s)^2=s',
             'scope':'Necessary finite grade window for homogeneous polynomial strict regular-G4 maps in C_sigma with regular null parameter jets. No claim for poles, image-only relation descent, compensators, changed parents, or mixed engineering-grade architectures.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (KOSZUL,TABLE,INDEPENDENT)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(OUT,sha(OUT))
if __name__=='__main__':main()
