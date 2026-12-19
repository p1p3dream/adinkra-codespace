#!/usr/bin/env python3
"""Extract compact modular left-null certificates for the full j4 gate."""

from hashlib import sha256
import json
from pathlib import Path
import struct

DIR = Path("results/direct_splitting_fourform330_d1_20261031")
P = 65521


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    source = DIR / "theta12_full_j4_mod_matrix.bin"
    raw = source.read_bytes()
    assert raw[:8] == b"J4MOD001"
    prime, ncols, nrows = struct.unpack_from("<3I", raw, 8)
    assert (prime, ncols, nrows) == (P, 434, 748)
    assert len(raw) == 20 + 2*ncols*nrows
    all_columns = [struct.unpack_from("<748H", raw, 20 + 1496*i) for i in range(ncols)]
    rows = [[all_columns[c][r] for c in range(432)] for r in range(nrows)]
    defects = [[all_columns[432+i][r] for r in range(nrows)] for i in range(2)]
    basis = {}
    relations = []
    for row_index, original in enumerate(rows):
        work = original[:]
        rep = {row_index: 1}
        for pivot in sorted(basis):
            scale = work[pivot]
            if not scale:
                continue
            bvec, brep = basis[pivot]
            work = [(a-scale*b) % P for a,b in zip(work,bvec)]
            for key, value in brep.items():
                next_value = (rep.get(key,0)-scale*value) % P
                if next_value:
                    rep[key] = next_value
                else:
                    rep.pop(key,None)
        pivot = next((i for i,value in enumerate(work) if value),None)
        if pivot is None:
            response = [sum(value*defects[j][r] for r,value in rep.items()) % P for j in range(2)]
            relations.append((rep,response))
            continue
        inv = pow(work[pivot],-1,P)
        work = [v*inv % P for v in work]
        rep = {r:v*inv % P for r,v in rep.items()}
        for old_pivot,(old_vec,old_rep) in list(basis.items()):
            scale = old_vec[pivot]
            if not scale:
                continue
            old_vec = [(a-scale*b) % P for a,b in zip(old_vec,work)]
            old_rep = dict(old_rep)
            for key,value in rep.items():
                next_value = (old_rep.get(key,0)-scale*value) % P
                if next_value:
                    old_rep[key] = next_value
                else:
                    old_rep.pop(key,None)
            basis[old_pivot] = old_vec,old_rep
        basis[pivot] = work,rep
    assert len(basis)==348 and len(relations)==400
    nonzero = sorted((entry for entry in relations if any(entry[1])),key=lambda entry:len(entry[0]))
    first = nonzero[0]
    second = next(entry for entry in nonzero[1:] if
                  (first[1][0]*entry[1][1]-first[1][1]*entry[1][0])%P)
    determinant = (first[1][0]*second[1][1]-first[1][1]*second[1][0])%P
    witnesses = []
    for rep,response in (first,second):
        assert all(sum(value*rows[r][c] for r,value in rep.items())%P==0 for c in range(432))
        witnesses.append({"support": [[r,v] for r,v in sorted(rep.items())],
                          "support_size": len(rep), "defect_responses": response})
    result = {"schema":"theta12_full_j4_mod_dual_v1","passed":True,
              "prime":P,"source_columns":432,"target_rows":748,"source_rank":348,
              "left_nullity":400,"nonzero_defect_relations":len(nonzero),
              "witnesses":witnesses,"response_determinant_mod":determinant,
              "matrix_sha256":sha(source),
              "boundary":"Modular left-null diagnostics only. Exact rational lift, all-source identities, alternative theta-ten leading symbols, other target grades, and full first lift remain open."}
    out=DIR/"theta12_full_j4_mod_dual.json"
    out.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(out,sha(out),[len(x[0]) for x in (first,second)],determinant)


if __name__=="__main__":
    main()
