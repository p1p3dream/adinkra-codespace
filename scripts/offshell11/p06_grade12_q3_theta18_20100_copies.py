#!/usr/bin/env python3
"""Export all three theta18 20100 longitudinal source copies at grade12 q3."""
from __future__ import annotations

import hashlib
import json
import math
import struct
import sys
from collections import defaultdict
from pathlib import Path

from p06_grade14_q2_theta18_00010_copies import cyclic
from p06_grade20_q3_20100_longitudinal_export import fifth
from p06_grade20_q3_20100_cyclic_payload import weight
from p06_psi_gamma_traceless_highest import source_step

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"scripts"))
from generate_level18_direct_kernels import half_groups, highest, weight_basis

BASE = ROOT/"docs/11d-offshell-work/P06"
ARCHIVE = ROOT/"data/eleven_dimensional_spinor_bridge"
PATHS = BASE/"actual-image-curvature-fourform-grade20-q3-20100-pbw-path-basis.json"
OLD = BASE/"actual-image-curvature-fourform-grade20-q3-20100-longitudinal.json"
FIELD = BASE/"actual-image-curvature-fourform-grade18-hook-regular-field-independent-audit.json"
OUT = BASE/"actual-image-curvature-fourform-grade12-q3-theta18-20100-copies.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    source_basis = weight_basis(18,highest("20100"),half_groups(0),half_groups(16))
    paths = [tuple(p) for p in json.loads(PATHS.read_text())['final_paths']]
    coeffs = json.loads(OLD.read_text())['integer_path_coefficients']
    assert len(paths)==len(coeffs)==21
    field = json.loads(FIELD.read_text())
    assert field['passed'] and field['q3_20100']['opposite_invariant_pairing']=='9'
    entries=[]; emitted=[]
    for copy in (1,2,3):
        archive=ARCHIVE/f"level18_20100_highest_weight_kernel_{copy}.i16le"
        blob=archive.read_bytes()
        assert len(blob)==2*len(source_basis)
        values=struct.unpack("<"+"h"*len(source_basis),blob)
        seed={m:v for m,v in zip(source_basis,values) if v}
        assert seed and all(not source_step(seed,r,True) for r in range(5))
        state=defaultdict(int)
        for path,c in zip(paths,coeffs):
            if not c:continue
            descendant=seed
            for root in path:
                descendant=source_step(descendant,root,False)
            for mask,value in descendant.items():
                state[mask]+=c*value
        state={m:v for m,v in state.items() if v}
        assert state and all(not source_step(state,r,True) for r in range(4))
        assert not fifth(state)
        assert all(weight(m)==(2,2,2,0,0) for m in state)
        divisor=math.gcd(*state.values())
        state={m:v//divisor for m,v in state.items()}
        emitted.append(state)
        positive=BASE/f"actual-image-curvature-fourform-grade12-q3-theta18-20100-copy{copy}-positive-D5.bin"
        positive.write_bytes(b"P06G12L1"+struct.pack("<I",len(state))+
                             b"".join(struct.pack("<Iq",m,v) for m,v in sorted(state.items())))
        payload,phases=cyclic(state)
        path=BASE/f"actual-image-curvature-fourform-grade12-q3-theta18-20100-copy{copy}-longitudinal.bin"
        path.write_bytes(b"P06PSGH1"+struct.pack("<I",len(payload))+
                         b"".join(struct.pack("<Iq",m,v) for m,v in sorted(payload.items())))
        entries.append({"copy":copy,"archive":str(archive.relative_to(ROOT)),
                        "archive_sha256":sha(archive),"seed_support":len(seed),
                        "D5_support":len(state),"source_divisor":divisor,
                        "five_D5_raising_checks":True,"cyclic_phase":phases,
                        "formal_degree":14,"positive_D5":str(positive.relative_to(ROOT)),
                        "positive_D5_sha256":sha(positive),
                        "payload":str(path.relative_to(ROOT)),"payload_sha256":sha(path),
                        "first_positive":list(min(state.items())),"first_cuda":list(min(payload.items()))})
    assert len(emitted)==3
    # Distinct leading archive copies remain linearly independent under the
    # unique D5-longitudinal projection in each B5 summand.
    sample=sorted(set().union(*(set(v) for v in emitted)))
    first=None;second=None;minor=None
    for mask in sample:
        row=tuple(v.get(mask,0) for v in emitted)
        if first is None:
            if any(row):first=(mask,row)
            continue
        if second is None:
            a=first[1]
            cross=(a[1]*row[2]-a[2]*row[1],
                   a[2]*row[0]-a[0]*row[2],
                   a[0]*row[1]-a[1]*row[0])
            if any(cross):second=(mask,row,cross)
            continue
        determinant=sum(x*y for x,y in zip(second[2],row))
        if determinant:
            minor=[first[0],second[0],mask,determinant]
            break
    assert minor is not None
    report={"schema":"p06-grade12-q3-theta18-20100-three-copy-v1","passed":True,
            "E3_source":"H2(V) tensor Lambda3(V)","source_weight_basis_columns":len(source_basis),
            "D5_path_count":len(paths),"D5_path_sha256":sha(PATHS),
            "physical_E3_opposite_pairing":"9","physical_field_proof_sha256":sha(FIELD),
            "D5_three_copy_rank":3,"independence_minor":minor,"entries":entries,
            "scope":"Three independent archived theta18 20100 B5 copies lowered to D5 longitudinal120 and transported through exact cyclic formal-degree14 bridge. Hom scales free. No C_sigma, Fhat or selector."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),[e['D5_support'] for e in entries])


if __name__=='__main__':main()
