#!/usr/bin/env python3
"""Independent complete sparse-stream audit of grade-six rank witnesses."""

import hashlib
import itertools
import json
import struct
from pathlib import Path

from p06_grade6_full56_allcharge_remote_rank_v1 import paths_for

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = P06 / "actual-image-curvature-fourform-grade6-full56-source-manifest-v1.json"
DRESSED = P06 / "actual-image-curvature-fourform-grade6-dressed-reuse-independent-v1.json"
RANK = P06 / "actual-image-curvature-fourform-grade6-full56-allcharge-remote-rank-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade6-full56-sparse-independent-v1.json"
PRIMES = (1000003, 1000033, 1000037)
WIDTH = 56


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def det3(matrix):
    a,b,c = matrix[0]
    d,e,f = matrix[1]
    g,h,i = matrix[2]
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def adj3(matrix):
    a,b,c = matrix[0]
    d,e,f = matrix[1]
    g,h,i = matrix[2]
    return [[e*i-f*h,c*h-b*i,b*f-c*e],
            [f*g-d*i,a*i-c*g,c*d-a*f],
            [d*h-e*g,b*g-a*h,a*e-b*d]]


def rank_mod(rows, prime):
    basis = {}
    for row in rows:
        vector = [value % prime for value in row]
        for pivot in sorted(basis):
            if vector[pivot]:
                factor = vector[pivot]
                vector = [(a-factor*b) % prime for a,b in zip(vector,basis[pivot])]
        pivot = next((i for i,value in enumerate(vector) if value), None)
        if pivot is not None:
            inverse = pow(vector[pivot], -1, prime)
            basis[pivot] = [value*inverse % prime for value in vector]
    return len(basis)


def main():
    assert not OUT.exists()
    manifest, dressed, rank = [json.loads(path.read_text())
                               for path in (MANIFEST, DRESSED, RANK)]
    assert all(item["passed"] for item in (manifest,dressed,rank))
    assert manifest["complete_source_channels"] == rank["columns"] == WIDTH
    dressed_index = {(item["theta"],item["irrep"],item["copy"]): i
                     for i,item in enumerate(dressed["records"])}
    c_rows = [{}, {}, {}]
    wanted = {item["cell"] for branch in rank["branches"].values()
              for item in branch["image_witnesses"]}
    image = {cell: [0]*WIDTH for cell in wanted}
    columns = []
    for index,item in enumerate(manifest["entries"]):
        assert item["index"] == index
        normal,replay,normal_json,replay_json = paths_for(item,dressed_index)
        blob = normal.read_bytes()
        digest = hashlib.sha256(blob).hexdigest()
        assert digest == sha(replay) == rank["entries"][index]["normal_replay_sha256"]
        assert normal_json.read_bytes() == replay_json.read_bytes()
        report = json.loads(normal_json.read_text())
        assert blob[:8] == b"P06GAV1\0"
        cells,degree = struct.unpack_from("<II",blob,8)
        assert cells == 1639960 and degree == item["formal_degree"]
        position,counts,maxima = 16,[],[]
        for channel in range(4):
            count, = struct.unpack_from("<I",blob,position)
            position += 4
            end = position + 12*count
            previous,maximum = -1,0
            for cell,value in struct.iter_unpack("<Iq",blob[position:end]):
                assert previous < cell < cells and value
                previous = cell
                maximum = max(maximum,abs(value))
                if channel == 0:
                    if cell in image:
                        image[cell][index] = value
                else:
                    c_rows[channel-1].setdefault(cell,[0]*WIDTH)[index] = value
            position = end
            counts.append(count)
            maxima.append(maximum)
        assert position == len(blob)
        assert counts == rank["entries"][index]["counts"]
        assert maxima == rank["entries"][index]["maxima"]
        assert counts[0] == report["image_nonzero"]
        assert counts[1:] == report["membership_nonzero"]
        columns.append({"index":index,"degree":degree,"normal_replay_sha256":digest,
                        "counts":counts,"maxima":maxima})
        print("checked",index,flush=True)
    branches = {}
    for sign,channel in (("plus",1),("minus",2)):
        old = rank["branches"][sign]
        witnesses = old["C_witnesses"]
        assert len(witnesses) == old["C_exact_rank"] == 3
        basis = []
        for witness in witnesses:
            assert witness["channel"] in (channel,3)
            row = c_rows[witness["channel"]-1][witness["cell"]]
            assert row == witness["row"]
            basis.append(row)
        pivots = next((triple for triple in itertools.combinations(range(WIDTH),3)
                       if det3([[row[p] for p in triple] for row in basis])),None)
        assert pivots is not None
        matrix = [[row[p] for p in pivots] for row in basis]
        determinant,adjugate = det3(matrix),adj3(matrix)
        checked = 0
        for selected in (channel,3):
            for row in c_rows[selected-1].values():
                coefficient = [sum(row[pivots[i]]*adjugate[i][k] for i in range(3))
                               for k in range(3)]
                assert all(determinant*row[j] ==
                           sum(coefficient[k]*basis[k][j] for k in range(3))
                           for j in range(WIDTH))
                checked += 1
        assert checked == old["C_nonzero_rows_checked_exactly"] == 60612
        full = basis[:]
        for witness in old["image_witnesses"]:
            assert image[witness["cell"]] == witness["row"]
            full.append(witness["row"])
        assert len(full) == WIDTH
        modular = {str(prime): rank_mod(full,prime) for prime in PRIMES}
        assert all(value == WIDTH for value in modular.values())
        branches[sign] = {"C_exact_rank":3,"C_kernel_dimension":53,
                          "C_rows_checked_exactly":checked,
                          "C_pivot_columns":list(pivots),
                          "C_pivot_minor":str(determinant),
                          "joint_witness_rows":WIDTH,
                          "joint_modular_ranks":modular,
                          "Fhat_rank_on_C_kernel":53}
        print(sign,checked,modular,flush=True)
    report = {"schema":"p06-grade6-full56-sparse-independent-v1","passed":True,
              "columns":columns,"branches":branches,
              "input_sha256":{str(path.relative_to(ROOT)):sha(path)
                              for path in (MANIFEST,DRESSED,RANK)},
              "scope":"Independent normal/replay hash and sparse ABI parse of every one of 56 GPU streams, exact all-row C_sigma rank-three upper certificates and three-prime full-rank C+Fhat witness checks. This proves intrinsic image injectivity on the constrained 53-plane at p=z; null selector, mixed grade and irreducibility remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),flush=True)


if __name__ == "__main__":
    main()
