#!/usr/bin/env python3
"""Correct the archived three h6 raw rows by the missing inverse-transpose stage."""
from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import subprocess

from p06_grade14_h8_q1_dual_target_probe import read, write
from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
SOURCE = P06 / "actual-image-curvature-fourform-grade10-q3-theta16-primitive-sources.json"
OLD = P06 / "actual-image-curvature-fourform-grade10-h6-raw-three-row-independent-audit-v1.json"
POST = P06 / "actual-image-curvature-fourform-grade10-full38-post-h4-intersection-v1.json"
DRESSED = P06 / "actual-image-curvature-fourform-grade14-h4-three-source-independent-audit.json"
INVERSE = P06 / "actual-image-curvature-fourform-grade12-h7-inverse-dual-options.bin"
EXE = ROOT / "results/p06_grade14_filtered_rotor_generic"
OUT = P06 / "actual-image-curvature-fourform-grade10-h6-three-row-two-rotor-independent-v2.json"
ROWS = [(54817,26898),(6169,5739),(46241,27058)]
H6 = [4,5,6,7,22,23,32]


def sha(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def rank(rows: list[list[Fraction]]) -> int:
    basis = {}
    for source in rows:
        vec = source[:]
        for pivot in sorted(basis):
            if vec[pivot]:
                coeff = vec[pivot]
                vec = [x-coeff*y for x,y in zip(vec,basis[pivot])]
        pivot = next((j for j,x in enumerate(vec) if x),None)
        if pivot is not None:
            coeff = vec[pivot]
            basis[pivot] = [x/coeff for x in vec]
    return len(basis)


def main() -> None:
    assert not OUT.exists()
    source, old, post, dressed = [json.loads(p.read_text()) for p in (SOURCE,OLD,POST,DRESSED)]
    assert all(d["passed"] for d in (source,old,post,dressed))
    assert [[row["input"],row["output"]] for row in old["literal_rows"]] == [list(x) for x in ROWS]
    formal = []
    for item in source["entries"]:
        payload = ROOT / item["payload"]
        assert sha(payload) == item["payload_sha256"]
        theta = reconstruct(read(payload,b"P06PSGH1"),16,-1)
        for root in (2,1,0):
            theta = source_step(theta,root,False)
        formal.append(formal_from_theta(theta,16))
    corrected = []
    details = []
    bound = [SOURCE,OLD,POST,DRESSED,INVERSE,EXE]
    for (inp,out), old_row in zip(ROWS,old["literal_rows"]):
        suffix = "" if (inp,out)==ROWS[0] else f"-{inp}-{out}"
        unit_path = P06/f"actual-image-curvature-fourform-grade10-h6-primitive-one-row-dual-input{suffix}.bin"
        split_path = P06/f"actual-image-curvature-fourform-grade10-h6-primitive-one-row-dual-n6{suffix}.bin"
        formal_input = P06/f"actual-image-curvature-fourform-grade10-h6-two-rotor-three-row-{inp}-{out}-input-v2.bin"
        formal_path = P06/f"actual-image-curvature-fourform-grade10-h6-two-rotor-three-row-{inp}-{out}-formal-v2.bin"
        assert not formal_input.exists() and not formal_path.exists()
        split = read(split_path,b"P06F14O1")
        assert len(split) == old_row["independent_dual_formal_support"]
        write(formal_input,b"P06F14I1",split)
        run = subprocess.run([str(EXE),str(formal_input),str(INVERSE),str(formal_path),"-1"],
                             check=True,capture_output=True,text=True)
        dual = read(formal_path,b"P06F14O1")
        numerator = [sum(value*dual.get(mask,0) for mask,value in item.items()) for item in formal]
        assert all(value%512==0 for value in numerator)
        primitive = [value//512 for value in numerator]
        corrected.append(primitive)
        details.append({"input":inp,"output":out,"unit_dual_terms":len(read(unit_path,b"P06F14I1")),
                        "split_dual_terms":len(split),"formal_dual_terms":len(dual),
                        "primitive_raw_values":primitive,"archived_one_rotor_values":[0,0,0,0],
                        "second_adjoint_run":run.stdout.strip()})
        bound.extend((unit_path,split_path,formal_input,formal_path))
        print(inp,out,primitive,flush=True)
    dressed_values = [row["values"] for row in dressed["target_matrix"]] if isinstance(dressed["target_matrix"][0],dict) else dressed["target_matrix"]
    matrix = [a+b for a,b in zip(corrected,dressed_values)]
    assert all(len(row)==7 for row in matrix)
    branches = {}
    for sign in ("plus","minus"):
        basis = [[Fraction(x) for x in row] for row in post["branches"][sign]["post_h4_basis"]]
        projected = [[sum(Fraction(row[k])*basis[j][H6[k]] for k in range(7)) for j in range(25)]
                     for row in matrix]
        branches[sign] = {"raw_rank_on_post_h4_25":rank(projected),
                          "corrected_projected_rows":[[str(x) for x in row] for row in projected]}
    result = {"schema":"p06-grade10-h6-three-row-two-rotor-independent-v2","passed":True,
              "selected_rows":[list(x) for x in ROWS],"h6_source_indices":H6,
              "rows":details,"corrected_three_by_seven_raw_matrix":matrix,
              "branches":branches,
              "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in bound},
              "supersession_reason":"The archived one-rotor dual paired a unit-to-split covector with a formal source. The missing inverse-transpose second stage changes the primitive h6 columns, so old source kernels require recomputation.",
              "scope":"Corrected raw target matrix and rank on post-h4 constrained25 source, not ambient h5 correction quotient. Old later selected bases are not justified by their archived h6 dependency."}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(OUT.relative_to(ROOT),sha(OUT),flush=True)


if __name__=="__main__":main()
