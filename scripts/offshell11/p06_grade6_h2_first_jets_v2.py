#!/usr/bin/env python3
"""Correct first-height-two source jets, including dressed N0 at index 43."""

import hashlib
import json
import math
import struct
import subprocess
from pathlib import Path

from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source
from p06_grade12_h15_h17_pair_rotor_independent_audit import pair_data, selected_radical
from p06_grade6_contracted_highest_export_v1 import rank_mod

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = P06 / "actual-image-curvature-fourform-grade6-full56-source-manifest-v1.json"
FORMULA = P06 / "actual-image-curvature-fourform-grade10-height-formula-v3-independent-audit.json"
OPTIONS = P06 / "actual-image-curvature-fourform-grade14-q1-h8-inverse-rotor-options.bin"
EXE = ROOT / "results/p06_grade14_filtered_rotor_generic"
V1 = P06 / "actual-image-curvature-fourform-grade6-h2-first-jets-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade6-h2-first-jets-v2.json"
ACTIVE = (25, 26, 27, 43)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, magic, state):
    path.write_bytes(magic + struct.pack("<I", len(state)) +
                     b"".join(struct.pack("<Iq", mask, value)
                              for mask, value in sorted(state.items())))


def read(path, magic):
    blob = path.read_bytes()
    assert blob[:8] == magic
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12+12*count
    rows = [struct.unpack_from("<Iq", blob, 12+12*i) for i in range(count)]
    assert rows == sorted(rows) and len(dict(rows)) == count
    return dict(rows)


def bound(item):
    q, theta, power = item["q"], item["theta"], item["s_power"]
    free = 32-theta
    candidates = []
    for radical in range(17):
        excess = q-1+radical-free//2
        if (0 <= free-radical <= 16 and excess >= 0 and excess % 2 == 0
                and excess//2 >= power):
            candidates.append((radical+excess, radical, excess//2))
    assert candidates
    return min(candidates)


def main():
    assert not OUT.exists()
    manifest = json.loads(MANIFEST.read_text())
    formula = json.loads(FORMULA.read_text())
    v1 = json.loads(V1.read_text())
    assert manifest["passed"] and formula["passed"] and v1["passed"]
    assert len(manifest["entries"]) == 56
    floors = {item["index"]: bound(item) for item in manifest["entries"]}
    assert sorted(index for index, value in floors.items() if value[0] == 2) == list(ACTIVE)
    assert min(value[0] for value in floors.values()) == 2
    assert all(value[0] >= 4 for index,value in floors.items() if index not in ACTIVE)
    signs = pair_data()
    records, jets = [], []
    bindings = {str(path.relative_to(ROOT)): sha(path)
                for path in (MANIFEST, FORMULA, OPTIONS, EXE, V1)}
    for index in ACTIVE:
        item = manifest["entries"][index]
        height, radical, s_order = floors[index]
        assert height == 2 and (radical, s_order) == ((0, 1) if index == 43 else (2, 0))
        formal = formal_source(dict(item, theta_degree=item["theta"]))
        assert formal and all(mask.bit_count() == item["formal_degree"] for mask in formal)
        formal_path = P06 / f"actual-image-curvature-fourform-grade6-column{index:02d}-common-formal-v1.bin"
        numerator_path = P06 / f"actual-image-curvature-fourform-grade6-column{index:02d}-h2-n{radical}-numerator-v2.bin"
        jet_path = P06 / f"actual-image-curvature-fourform-grade6-column{index:02d}-h2-n{radical}-jet-v2.bin"
        assert not numerator_path.exists() and not jet_path.exists()
        assert read(formal_path,b"P06F14I1") == formal
        sampled, numerator = selected_radical(formal,radical,signs,True)
        assert numerator and sampled["nonzero"] == len(numerator)
        subprocess.run([str(EXE),str(formal_path),str(OPTIONS),str(numerator_path),str(radical)],
                       check=True,capture_output=True,text=True)
        assert read(numerator_path,b"P06F14O1") == numerator
        assert all(value % 2 == 0 for value in numerator.values())
        jet = {mask:value//2 for mask,value in numerator.items()}
        assert jet and all((mask&65535).bit_count() == radical and
                           mask.bit_count() == item["formal_degree"] for mask in jet)
        if index != 43:
            old = P06 / f"actual-image-curvature-fourform-grade6-column{index:02d}-h2-jet-v1.bin"
            assert read(old,b"P06H06J1") == jet
        write(jet_path,b"P06H06J1",jet)
        jets.append(jet)
        for path in (formal_path,numerator_path,jet_path):
            bindings[str(path.relative_to(ROOT))] = sha(path)
        records.append({"index":index,"q":item["q"],"theta":item["theta"],
                        "irrep":item["irrep"],"copy":item["copy"],
                        "s_power":item["s_power"],"height_floor":height,
                        "radical_degree":radical,"radial_s_order":s_order,
                        "formal_terms":len(formal),"h2_terms":len(jet),
                        "jet_gcd":math.gcd(*jet.values()),
                        "first_cell":list(min(jet.items())),
                        "jet_payload":str(jet_path.relative_to(ROOT)),
                        "jet_payload_sha256":sha(jet_path)})
        print(index,len(formal),len(jet),flush=True)
    ranks = {str(prime):rank_mod(jets,prime) for prime in (1000000007,2147483647)}
    assert ranks == {"1000000007":4,"2147483647":4}
    report = {"schema":"p06-grade6-h2-first-jets-v2","passed":True,
              "source_channels":56,"h2_possible_indices":list(ACTIVE),
              "other_channels_with_formula_floor_at_least_four":52,
              "supersedes_v1_error":"v1 incorrectly used N2 for dressed source index 43; its first h2 jet is N0 with s order one",
              "actual_h2_source_rank_two_primes":ranks,
              "records":records,"input_sha256":bindings,
              "scope":"Complete corrected generic h2 candidate enumeration and exact actual split h2 jets on all four candidates, with full Python/C++ rotor agreement and two-prime rank four. This is source-side only; the preceding h1 ambient correction and Fhat target rows must be checked before any selector equation is necessary."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),ranks)


if __name__ == "__main__":
    main()
