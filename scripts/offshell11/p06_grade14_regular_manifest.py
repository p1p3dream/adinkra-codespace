#!/usr/bin/env python3
"""Exact grade14 regular four-form source inventory and geometric GPU fixtures."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import numpy as np

from p06_grade16_regular_manifest import pair_source, lift
from p06_grade20_q1_longitudinal_source import GAMMA, OUT, ROOT, reverse32, sign, theta_sign


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    finite = OUT / "actual-image-curvature-fourform-koszul-finite-presentation.json"
    table = OUT / "actual-image-curvature-fourform-engineering-grade-table.json"
    f = json.loads(finite.read_text())
    assert f["regular_G4_module_rank"] == 154
    primitive = {(r["theta"], r["momentum_degree"]): r["multiplicity"]
                 for r in f["regular_G4_primitive_by_theta_and_momentum"]}
    expected = {(16, 1): 2, (18, 2): 3, (20, 3): 2, (22, 4): 4, (24, 5): 1}
    assert {k: primitive[k] for k in expected} == expected
    # Primitive channels and s-multiples, with actual source q=(theta-14)/2.
    channels = [
        (16, 1, 0, "00100", 2),
        (18, 2, 0, "00010", 2), (18, 2, 0, "10100", 1),
        (20, 3, 0, "20100", 2), (20, 3, 1, "00100", 1),
        (22, 4, 0, "20010", 3), (22, 4, 0, "30100", 1),
        (22, 4, 1, "00010", 1),
        (24, 5, 0, "30010", 1), (24, 5, 1, "20100", 1),
        (24, 5, 2, "00100", 1),
        (26, 6, 1, "20010", 1), (26, 6, 2, "00010", 1),
        (28, 7, 3, "00100", 1), (30, 8, 3, "00010", 1),
    ]
    assert sum(row[4] for row in channels) == 20
    for n, q, s_power, _, _ in channels:
        assert n - 2*q == 14 and q - 2*s_power >= 1
    gamma_blob = GAMMA.read_bytes()
    assert gamma_blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gamma_blob, dtype="<i2", count=11*32*32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    charge = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        charge[a, 31-a] = sign(a)
    z3 = 8 * gamma[6] @ gamma[7] @ gamma[8] @ (-charge)
    z4 = 8 * gamma[0] @ gamma[6] @ gamma[7] @ gamma[8] @ (-charge)
    b3 = charge @ gamma[1] @ gamma[2] @ gamma[3]
    b4 = charge @ gamma[0] @ gamma[1] @ gamma[2] @ gamma[3]
    pairing3 = sum(int(b3[a,b]*z3[a,b]) for a in range(32) for b in range(a+1,32))
    pairing4 = sum(int(b4[a,b]*z4[a,b]) for a in range(32) for b in range(a+1,32))
    assert (pairing3, pairing4) == (16, -16)
    bases = {"00100": pair_source(z3), "00010": pair_source(z4)}
    specs = [
        ("q1-theta16-00100", 1, 16, 7, "00100", 0),
        ("q2-theta18-00010", 2, 18, 6, "00010", 0),
        ("q3-theta20-00100", 3, 20, 5, "00100", 1),
        ("q4-theta22-00010", 4, 22, 4, "00010", 1),
        ("q5-theta24-00100", 5, 24, 3, "00100", 2),
        ("q6-theta26-00010", 6, 26, 2, "00010", 2),
        ("q7-theta28-00100", 7, 28, 1, "00100", 3),
        ("q8-theta30-00010", 8, 30, 0, "00010", 3),
    ]
    entries = []
    for name, q, n, power, label, s_power in specs:
        d = 32-n
        formal = lift(bases[label], power)
        assert formal and all(mask.bit_count() == d for mask in formal)
        theta = {reverse32(mask): val*theta_sign(reverse32(mask),d)
                 for mask,val in formal.items()}
        assert all(formal[reverse32(mask)] == val*theta_sign(mask,d)
                   for mask,val in theta.items())
        path = OUT / f"actual-image-curvature-fourform-grade14-{name}-longitudinal.bin"
        path.write_bytes(b"P06PSGH1" + struct.pack("<I",len(theta)) +
                         b"".join(struct.pack("<Iq",m,v) for m,v in sorted(theta.items())))
        mutant = path.with_name(path.stem+"-mutant.bin")
        blob = bytearray(path.read_bytes())
        first_mask, first_val = struct.unpack_from("<Iq",blob,12)
        struct.pack_into("<q",blob,16,first_val+1)
        mutant.write_bytes(blob)
        assert mutant.read_bytes()[24:] == path.read_bytes()[24:]
        entries.append({"name":name,"theta_degree":n,"momentum_degree":q,
                        "s_power":s_power,"irrep":label,"formal_degree":d,
                        "L_power":power,"terms":len(theta),
                        "max_abs_coefficient":max(map(abs,theta.values())),
                        "formal_first":list(min(formal.items())),
                        "theta_first":list(min(theta.items())),
                        "payload":str(path.relative_to(ROOT)),"payload_sha256":sha(path),
                        "mutant":str(mutant.relative_to(ROOT)),"mutant_sha256":sha(mutant),
                        "mutated_first_coefficient":first_val+1})
    assert len(entries) == 8
    receipt = {
        "schema":"p06-grade14-regular-source-manifest-v1","passed":True,
        "complete_regular_source_inventory":True,"complete_source_payload_export":False,
        "complete_constraint_rank":False,
        "source_family_dimension":20,
        "primitive_channels":12,"s_dressed_channels":8,
        "channels_by_theta_q_s_irrep_multiplicity": [
            {"theta":n,"q":q,"s_power":s,"irrep":label,"multiplicity":mult}
            for n,q,s,label,mult in channels],
        "geometric_calibration_columns":entries,
        "pairing_B3_Z3":pairing3,"pairing_B4_Z4":pairing4,
        "field_input":"p=z, A=z wedge v1 wedge v2 wedge v3, i_p A=v1 wedge v2 wedge v3, s=1",
        "selector_parameter_guard":"Use A'=w1 wedge B with B=v2 wedge v3 wedge v4, P_G A'=p wedge B/2; never substitute p wedge B without its s factor.",
        "input_sha256": {str(p.relative_to(ROOT)):sha(p) for p in (finite,table,GAMMA)},
        "scope":"Exact 20-dimensional source-Hom inventory and eight typed geometric longitudinal payloads only. Twelve non-geometric Clebsch channels, GPU C_sigma/Fhat rank, null selector, and cross-grade mixing remain open.",
    }
    out = OUT / "actual-image-curvature-fourform-grade14-regular-source-manifest.json"
    out.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(out))


if __name__ == "__main__":
    main()
