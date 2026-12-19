#!/usr/bin/env python3
"""Two independent theta22 20100 regular E3 q3 longitudinal source copies."""
from __future__ import annotations

import hashlib
import json
import math
import struct
import sys
from collections import defaultdict
from pathlib import Path

from p06_curvature_fourform_theta28_scalar_gate import sign
from p06_grade18_hook_highest_seeds import coefficient
from p06_grade20_q3_20100_cyclic_payload import metric, reverse32, weight
from p06_grade20_q3_20100_longitudinal_export import fifth
from p06_psi_gamma_traceless_highest import source_step

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from generate_level18_direct_kernels import half_groups, highest, weight_basis

BASE = ROOT / "docs/11d-offshell-work/P06"
ARCHIVE = ROOT / "data/eleven_dimensional_spinor_bridge"
PATHS = BASE / "actual-image-curvature-fourform-grade20-q3-20100-pbw-path-basis.json"
OLD = BASE / "actual-image-curvature-fourform-grade20-q3-20100-longitudinal.json"
FIELD = BASE / "actual-image-curvature-fourform-grade18-hook-regular-field-independent-audit.json"
RECEIPT = BASE / "actual-image-curvature-fourform-grade16-q3-theta22-20100-copies.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def to_cuda(state):
    opposite = {}
    for mask, value in state.items():
        target = reverse32(mask)
        factor = -1  # (-1)^(22*21/2)
        for i in range(32):
            if mask >> i & 1:
                factor *= sign(i)
        opposite[target] = factor*value
    assert all(weight(mask) == (-2, -2, -2, 0, 0) for mask in opposite)
    assert all(not source_step(opposite, root, False) for root in range(4))
    payload = {}
    phases = set()
    for theta_mask, value in opposite.items():
        input_mask = theta_mask ^ 0xFFFFFFFF
        formal_mask = reverse32(input_mask)
        degree = formal_mask.bit_count()
        assert degree == 10
        bridge_sign = -1 if (sum(i for i in range(32) if formal_mask >> i & 1)
                             + degree*(degree+1)//2) & 1 else 1
        for i in range(32):
            if formal_mask >> i & 1:
                bridge_sign *= sign(i)
        adapter_sign = -1 if (degree*(degree-1)//2) & 1 else 1
        for i in range(32):
            if input_mask >> i & 1:
                adapter_sign *= metric(i if i < 16 else 31-i)
        phase = bridge_sign*adapter_sign
        phases.add(phase)
        payload[input_mask] = phase*value
    assert len(payload) == len(state) and len(phases) == 1
    return payload, sorted(phases)


def main():
    field = json.loads(FIELD.read_text())
    assert field["passed"] and field["q3_20100"]["opposite_invariant_pairing"] == "9"
    label = "20100"
    source_basis = weight_basis(18, highest(label), half_groups(0), half_groups(16))
    target_basis = weight_basis(22, highest(label), half_groups(0), half_groups(16))
    assert len(target_basis) == 7980
    paths = [tuple(path) for path in json.loads(PATHS.read_text())["final_paths"]]
    coeffs = json.loads(OLD.read_text())["integer_path_coefficients"]
    assert len(paths) == len(coeffs) == 21
    entries = []
    emitted = []
    for copy in (1, 2, 3):
        archive = ARCHIVE/f"level18_{label}_highest_weight_kernel_{copy}.i16le"
        blob = archive.read_bytes()
        assert len(blob) == 2*len(source_basis)
        values = struct.unpack("<"+"h"*len(source_basis), blob)
        seed = {mask:value for mask,value in zip(source_basis, values) if value}
        assert all(not source_step(seed, root, True) for root in range(5))
        highest22 = {mask:value for mask in target_basis
                     if (value:=coefficient(mask, seed, 2))}
        assert all(not source_step(highest22, root, True) for root in range(5))
        if not highest22:
            entries.append({"archive_copy":copy,"highest22_support":0,
                            "archive_sha256":sha(archive),"emitted":False})
            continue
        state = defaultdict(int)
        for path, c in zip(paths, coeffs):
            if not c:
                continue
            descendant = highest22
            for root in path:
                descendant = source_step(descendant, root, False)
            for mask, value in descendant.items():
                state[mask] += c*value
        state = {mask:value for mask,value in state.items() if value}
        assert state and all(not source_step(state, root, True) for root in range(4))
        assert not fifth(state)
        assert all(weight(mask) == (2, 2, 2, 0, 0) for mask in state)
        divisor = math.gcd(*state.values())
        state = {mask:value//divisor for mask,value in state.items()}
        positive_path = BASE/f"actual-image-curvature-fourform-grade16-q3-theta22-20100-copy{copy}-positive-D5.bin"
        positive_path.write_bytes(b"P06G16L1"+struct.pack("<I",len(state))+
                                  b"".join(struct.pack("<Iq",mask,value)
                                           for mask,value in sorted(state.items())))
        payload, phases = to_cuda(state)
        path = BASE/f"actual-image-curvature-fourform-grade16-q3-theta22-20100-copy{copy}-longitudinal.bin"
        path.write_bytes(b"P06PSGH1"+struct.pack("<I",len(payload))+
                         b"".join(struct.pack("<Iq",mask,value)
                                  for mask,value in sorted(payload.items())))
        entries.append({"archive_copy":copy,"archive_sha256":sha(archive),
                        "highest22_support":len(highest22),
                        "D5_longitudinal_support":len(state),
                        "gcd_divisor":divisor,"cyclic_phase":phases,
                        "positive_D5_payload":str(positive_path.relative_to(ROOT)),
                        "positive_D5_sha256":sha(positive_path),
                        "payload":str(path.relative_to(ROOT)),
                        "payload_sha256":sha(path),
                        "payload_max_abs":max(map(abs,payload.values())),
                        "emitted":True})
        emitted.append(state)
    assert len(emitted) == 2 and emitted[0] != emitted[1]
    assert any(mask not in emitted[1] for mask in emitted[0]) or any(mask not in emitted[0] for mask in emitted[1])
    report={"schema":"p06-grade16-q3-theta22-20100-two-copy-v1","passed":True,
            "E3_source":"H2(V) tensor Lambda3(V)",
            "source_map":"regular four-form map U(i_p A) with q3 and theta22",
            "field_input":"p=z, A=z wedge v1 wedge v2 wedge v3, i_p A=v1 wedge v2 wedge v3",
            "D5_path_count":21,"D5_path_sha256":sha(PATHS),
            "physical_E3_opposite_pairing":"9","physical_field_proof_sha256":sha(FIELD),
            "entries":entries,
            "scope":"Two independent target copy lines at theta22 after exact L^2 wedge, D5 PBW descent and contragredient cyclic adapter. The archived exact H2(V) tensor Lambda3(V) field pairing is nonzero, so both lines are physical longitudinal maps up to free Hom scales. C_sigma and selector untested."}
    RECEIPT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(RECEIPT))


if __name__=="__main__":
    main()
