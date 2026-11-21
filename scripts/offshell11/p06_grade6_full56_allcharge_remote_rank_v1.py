#!/usr/bin/env python3
"""Exact source-constraint and two-prime image ranks on all 56 GPU streams."""

import hashlib
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = P06 / "actual-image-curvature-fourform-grade6-full56-source-manifest-v1.json"
DRESSED = P06 / "actual-image-curvature-fourform-grade6-dressed-reuse-independent-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade6-full56-allcharge-remote-rank-v1.json"
PRIMES = (1000003, 1000033)
WIDTH = 56


def sha(path):
    with path.open("rb") as stream:
        digest = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def paths_for(item, dressed_index):
    q, label, copy = item["q"], item["irrep"], item["copy"]
    if item["source_class"] == "dressed_reuse":
        run = P06 / "curvature-fourform-grade6-dressed38-allcharge-v1"
        base = f"column{dressed_index[item['theta'], label, copy]:02d}"
    elif q == 1:
        run = P06 / "curvature-fourform-grade6-q1-canary-v1"
        return (run / "q1.bin", run / "q1-replay.bin",
                run / "q1.json", run / "q1-replay.json")
    elif q in (2, 3, 4):
        run = P06 / "curvature-fourform-grade6-partial9-allcharge-v1"
        base = f"q{q}-{label}-copy{copy}"
    elif q == 5:
        run = P06 / "curvature-fourform-grade6-q5-primitive5-allcharge-v1"
        base = f"{label}-copy{copy}"
    else:
        assert q == 6
        run = P06 / "curvature-fourform-grade6-q6-primitive3-allcharge-v1"
        base = f"{label}-copy{copy}"
    return (run / f"{base}-normal.bin", run / f"{base}-replay.bin",
            run / f"{base}-normal.json", run / f"{base}-replay.json")


def parse(path, degree):
    with path.open("rb") as stream:
        data = mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ)
        assert data[:8] == b"P06GAV1\0"
        cells, found = struct.unpack_from("<II", data, 8)
        assert cells == 1639960 and found == degree
        position = 16
        channels, counts, maxima = [], [], []
        for _ in range(4):
            count, = struct.unpack_from("<I", data, position)
            position += 4
            previous, records, maximum = -1, {}, 0
            for cell, value in struct.iter_unpack("<Iq", data[position:position+12*count]):
                assert previous < cell < cells and value
                records[cell] = value
                previous = cell
                maximum = max(maximum, abs(value))
            position += 12*count
            channels.append(records)
            counts.append(count)
            maxima.append(maximum)
        assert position == len(data)
        data.close()
    return channels, counts, maxima


def modular_add(row, basis, prime):
    vector = [value % prime for value in row]
    for pivot in sorted(basis):
        if vector[pivot]:
            factor = vector[pivot]
            old = basis[pivot]
            vector = [(a-factor*b) % prime for a,b in zip(vector, old)]
    pivot = next((i for i, value in enumerate(vector) if value), None)
    if pivot is None:
        return False
    inverse = pow(vector[pivot], -1, prime)
    basis[pivot] = [value*inverse % prime for value in vector]
    return True


def exact_basis(rows):
    basis = {}
    for row in rows:
        vector = [Fraction(value) for value in row]
        for pivot in sorted(basis):
            if vector[pivot]:
                factor = vector[pivot]
                vector = [a-factor*b for a,b in zip(vector,basis[pivot])]
        pivot = next((i for i, value in enumerate(vector) if value), None)
        if pivot is not None:
            inverse = 1/vector[pivot]
            basis[pivot] = [value*inverse for value in vector]
    return basis


def check_span(row, basis):
    vector = [Fraction(value) for value in row]
    for pivot in sorted(basis):
        if vector[pivot]:
            factor = vector[pivot]
            vector = [a-factor*b for a,b in zip(vector,basis[pivot])]
    assert not any(vector)


def main():
    assert not OUT.exists()
    manifest = json.loads(MANIFEST.read_text())
    dressed = json.loads(DRESSED.read_text())
    assert manifest["passed"] and dressed["passed"]
    assert manifest["complete_source_channels"] == WIDTH
    dressed_index = {(item["theta"], item["irrep"], item["copy"]): i
                     for i, item in enumerate(dressed["records"])}
    assert len(dressed_index) == 38
    columns, records = [], []
    for item in manifest["entries"]:
        index = item["index"]
        assert index == len(columns)
        payload = ROOT / item["payload"]
        assert sha(payload) == item["payload_sha256"]
        normal, replay, normal_json, replay_json = paths_for(item, dressed_index)
        normal_sha = sha(normal)
        assert normal_sha == sha(replay)
        assert normal_json.read_bytes() == replay_json.read_bytes()
        report = json.loads(normal_json.read_text())
        assert report["passed"] and report["source_grade"] == item["formal_degree"]
        assert report["matrix_checks"] == report["matrix_cells"] == 1639960
        channels, counts, maxima = parse(normal, item["formal_degree"])
        assert counts[0] == report["image_nonzero"]
        assert counts[1:] == report["membership_nonzero"]
        assert maxima[0] == report["image_max_abs"]
        assert maxima[1:] == report["membership_maximum"]
        columns.append(channels)
        records.append({"index": index, "normal_binary": str(normal.relative_to(ROOT)),
                        "normal_replay_sha256": normal_sha,
                        "normal_json_sha256": sha(normal_json),
                        "counts": counts, "maxima": maxima})
        print("parsed", index, counts, flush=True)
    branches = {}
    for sign, constraint in (("plus", 1), ("minus", 2)):
        keys = sorted(set().union(*(set(column[constraint]) | set(column[3])
                                    for column in columns)))
        witnesses = []
        basis_mod = {prime: {} for prime in PRIMES}
        checked = 0
        for channel in (constraint, 3):
            for cell in keys:
                row = [column[channel].get(cell, 0) for column in columns]
                if not any(row):
                    continue
                changes = [modular_add(row, basis_mod[prime], prime) for prime in PRIMES]
                assert changes[0] == changes[1]
                if changes[0]:
                    witnesses.append({"channel": channel, "cell": cell, "row": row})
                checked += 1
        rank = len(witnesses)
        exact = exact_basis([item["row"] for item in witnesses])
        assert len(exact) == rank and all(len(basis_mod[p]) == rank for p in PRIMES)
        for channel in (constraint, 3):
            for cell in keys:
                row = [column[channel].get(cell, 0) for column in columns]
                if any(row):
                    check_span(row, exact)
        joint = {prime: {} for prime in PRIMES}
        for witness in witnesses:
            assert all(modular_add(witness["row"], joint[prime], prime)
                       for prime in PRIMES)
        image_witnesses = []
        image_keys = sorted(set().union(*(column[0] for column in columns)))
        for cell in image_keys:
            row = [column[0].get(cell, 0) for column in columns]
            changes = [modular_add(row, joint[prime], prime) for prime in PRIMES]
            assert changes[0] == changes[1]
            if changes[0]:
                image_witnesses.append({"channel": 0, "cell": cell, "row": row})
            if len(joint[PRIMES[0]]) == WIDTH:
                break
        joint_rank = len(joint[PRIMES[0]])
        assert all(len(joint[p]) == joint_rank for p in PRIMES)
        branches[sign] = {"C_exact_rank": rank,
                          "C_kernel_dimension": WIDTH-rank,
                          "C_nonzero_rows_checked_exactly": checked,
                          "C_witnesses": witnesses,
                          "C_plus_full_fhat_rank_at_two_primes": joint_rank,
                          "full_fhat_rank_on_C_kernel_lower_bound": joint_rank-rank,
                          "image_witnesses": image_witnesses,
                          "image_witnesses_saturate_full_source": joint_rank == WIDTH}
        print(sign, rank, joint_rank, joint_rank-rank, flush=True)
    report = {"schema": "p06-grade6-full56-allcharge-remote-rank-v1", "passed": True,
              "columns": WIDTH, "primes": list(PRIMES), "entries": records,
              "branches": branches,
              "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                               for path in (MANIFEST, DRESSED)},
              "scope": "Complete grade-six homogeneous strict regular-G4 source at normalized generic nonnull p=z. Every GPU stream is hash/ABI/replay checked. Exact full C_sigma row-span ranks and two-prime joint C+Fhat ranks are certified. If joint rank is 56, Fhat is injective on the constrained C kernel. Null selectors, gauge quotient, mixed grades and universal irreducibility remain open."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), {sign: (value["C_exact_rank"], value["C_plus_full_fhat_rank_at_two_primes"])
                     for sign, value in branches.items()}, flush=True)


if __name__ == "__main__":
    main()
