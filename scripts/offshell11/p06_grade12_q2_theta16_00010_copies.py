#!/usr/bin/env python3
"""Export both grade12 q2 theta16 00010 regular-source lines."""
from __future__ import annotations

import hashlib
import json
import math
import struct
import sys
from pathlib import Path

from p06_grade14_q1_theta16_two_copies import source_to_cuda
from p06_grade20_q3_20100_longitudinal_export import fifth
from p06_psi_gamma_traceless_highest import WEIGHTS, source_step

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from generate_level18_direct_kernels import half_groups, highest, weight_basis

BASE = ROOT / "docs/11d-offshell-work/P06"
ARCHIVE = ROOT / "data/eleven_dimensional_spinor_bridge"
OUT = BASE / "actual-image-curvature-fourform-grade12-q2-theta16-00010-copies.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_payload(path: Path) -> dict[int, int]:
    blob = path.read_bytes()
    assert blob[:8] == b"P06PSGH1"
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    return dict(struct.unpack_from("<Iq", blob, 12+12*i) for i in range(count))


def main() -> None:
    basis = weight_basis(16, highest("00010"), half_groups(0), half_groups(16))
    entries = []
    payloads = []
    for copy in (1, 2):
        archive = ARCHIVE / f"level16_00010_highest_weight_kernel_{copy}.i16le"
        blob = archive.read_bytes()
        assert len(blob) == 2 * len(basis)
        coefficients = struct.unpack("<" + "h"*len(basis), blob)
        seed = {mask: value for mask, value in zip(basis, coefficients) if value}
        assert seed and all(not source_step(seed, root, True) for root in range(5))
        state = source_step(source_step(seed, 3, False), 4, False)
        assert state and all(not source_step(state, root, True) for root in range(4))
        assert not fifth(state)
        assert all(tuple(sum(WEIGHTS[i][a] for i in range(32) if mask >> i & 1)
                         for a in range(5)) == (2,2,2,0,0) for mask in state)
        divisor = math.gcd(*state.values())
        state = {mask: value//divisor for mask, value in state.items()}
        payload, phases = source_to_cuda(state)
        payloads.append(payload)
        path = BASE / f"actual-image-curvature-fourform-grade12-q2-theta16-00010-copy{copy}-longitudinal.bin"
        path.write_bytes(b"P06PSGH1" + struct.pack("<I", len(payload)) +
                         b"".join(struct.pack("<Iq", m, v) for m, v in sorted(payload.items())))
        entries.append({"copy":copy, "archive":str(archive.relative_to(ROOT)),
                        "archive_sha256":sha(archive), "seed_support":len(seed),
                        "D5_support":len(state), "source_divisor":divisor,
                        "cyclic_phase":phases, "formal_degree":16,
                        "payload":str(path.relative_to(ROOT)), "payload_sha256":sha(path),
                        "first_theta":list(min(state.items())), "first_cuda":list(min(payload.items()))})
    geometric_path = BASE / "actual-image-curvature-fourform-grade12-q2-theta16-00010-longitudinal.bin"
    geometric = read_payload(geometric_path)
    comparisons = []
    for payload in payloads:
        first = next(iter(geometric))
        if set(geometric) == set(payload) and geometric[first] % payload[first] == 0:
            factor = geometric[first] // payload[first]
            comparisons.append(factor if geometric == {m:factor*v for m,v in payload.items()} else None)
        else:
            comparisons.append(None)
    assert sum(x is not None for x in comparisons) == 1
    geometric_copy = next(i+1 for i,x in enumerate(comparisons) if x is not None)
    other = 3-geometric_copy
    witness = next((m,payloads[other-1][m]) for m in sorted(payloads[other-1])
                   if m not in payloads[geometric_copy-1])
    receipt = {"schema":"p06-grade12-q2-theta16-two-copy-v1", "passed":True,
               "source_weight_basis_columns":len(basis), "entries":entries,
               "geometric_copy":geometric_copy,
               "geometric_equals_factor_times_copy":comparisons[geometric_copy-1],
               "geometric_payload_sha256":sha(geometric_path),
               "independence_witness_cuda":list(witness),
               "scope":"Two archived theta16 00010 B5 highest copies lowered to D5 longitudinal120 and transported through the exact cyclic CUDA bridge. Physical Hom scale, C_sigma, Fhat and null selector remain open."}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),geometric_copy,comparisons,[len(x) for x in payloads])


if __name__ == "__main__":
    main()
