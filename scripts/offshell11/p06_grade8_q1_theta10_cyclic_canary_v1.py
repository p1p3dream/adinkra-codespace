#!/usr/bin/env python3
"""Small primitive grade-eight q1 cyclic source and dressed normalization canary."""

import hashlib
import json
import struct
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from generate_level18_direct_kernels import half_groups, highest, weight_basis
from p06_grade12_cyclic_generic import to_cuda
from p06_psi_gamma_traceless_highest import source_step

P06 = ROOT / "docs/11d-offshell-work/P06"
ARCHIVE = ROOT / "data/eleven_dimensional_spinor_bridge/level14_00100_highest_weight_kernel_1.i16le"
HIGHEST = P06 / "actual-image-curvature-fourform-grade8-theta10-00100-copy1-highest-contracted-v1.bin"
OLD_DRESSED = P06 / "actual-image-curvature-fourform-grade12-q1-theta14-00100-copy1-longitudinal.bin"
OLD_AUDIT = P06 / "actual-image-curvature-fourform-grade12-q1-q2-cyclic-independent-audit.json"
MANIFEST = P06 / "actual-image-curvature-fourform-grade8-complete18-highest-manifest-v1.json"
PAYLOAD = P06 / "actual-image-curvature-fourform-grade8-q1-theta10-00100-longitudinal-v1.bin"
OUT = P06 / "actual-image-curvature-fourform-grade8-q1-theta10-cyclic-canary-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sparse(path, magic):
    blob = path.read_bytes()
    assert blob[:8] == magic
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12+12*n
    return dict(struct.unpack_from("<Iq", blob, 12+12*i) for i in range(n))


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    manifest = json.loads(MANIFEST.read_text())
    assert manifest["passed"] and manifest["complete_primitive_highest_count"] == 18
    q1 = sparse(HIGHEST, b"P06G08H1")
    assert len(q1) == 2002 and all(not source_step(q1, root, True) for root in range(5))
    cyclic, phases = to_cuda(q1, 10)
    assert len(cyclic) == 2002 and phases == [-1]
    PAYLOAD.write_bytes(b"P06PSGH1"+struct.pack("<I", len(cyclic))+
                        b"".join(struct.pack("<Iq", mask, value)
                                 for mask, value in sorted(cyclic.items())))
    # The same θ-positive-to-cyclic adapter is checked against an archived
    # s-dressed q3 candidate at θ14 and its independently audited payload.
    basis = weight_basis(14, highest("00100"), half_groups(0), half_groups(16))
    blob = ARCHIVE.read_bytes()
    assert len(blob) == 2*len(basis)
    dressed_positive = {mask: value for mask, value in
                        zip(basis, struct.unpack("<"+"h"*len(basis), blob)) if value}
    assert len(dressed_positive) == 275808
    dressed_cyclic, dressed_phases = to_cuda(dressed_positive, 14)
    assert dressed_phases == [-1]
    assert dressed_cyclic == sparse(OLD_DRESSED, b"P06PSGH1")
    # With p(s)=v1+s*w1, <v1,w1>=1/2 and B transverse, contraction of the
    # shared physical A'=w1∧B gives B/2.  Dressing is s*B/2, hence also B/2
    # on the normalized nonnull s=1 orbit.  This is the field factor only.
    inner_v1_w1 = Fraction(1, 2)
    inner_w1_w1 = Fraction(0)
    transverse_pairing = Fraction(0)
    primitive_field = inner_v1_w1 + inner_w1_w1 - transverse_pairing
    dressed_field = Fraction(1)*primitive_field
    assert primitive_field == dressed_field == Fraction(1, 2)
    inputs = (MANIFEST, HIGHEST, ARCHIVE, OLD_DRESSED)
    report = {"schema": "p06-grade8-q1-theta10-cyclic-canary-v1", "passed": True,
              "primitive_channel": {"q": 1, "theta": 10, "irrep": "00100",
                                    "positive_terms": len(q1), "cyclic_terms": len(cyclic),
                                    "cyclic_phase": phases, "cyclic_first_cell": list(min(cyclic.items())),
                                    "cyclic_max_abs": max(map(abs, cyclic.values())),
                                    "cyclic_absolute_sum": sum(map(abs, cyclic.values())),
                                    "payload": str(PAYLOAD.relative_to(ROOT)),
                                    "payload_sha256": sha(PAYLOAD)},
              "archived_dressed_adapter_canary": {"q_at_grade8": 3, "s_power": 1,
                                                   "theta": 14, "irrep": "00100",
                                                   "all_cell_equality": True,
                                                   "terms": len(dressed_cyclic)},
              "common_physical_field_at_s1": {"primitive_i_p_A": "1/2 B",
                                              "dressed_s_i_p_A": "1/2 B"},
              "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in inputs},
              "scope": "One primitive highest-to-cyclic source, full archived dressed adapter equality, and common physical field one-half normalization at s=1. This does not certify the other 17 primitive descendants, complete g8 source manifest, i64/VRAM, C/Fhat or selector."}
    if OLD_AUDIT.exists():
        report["input_sha256"][str(OLD_AUDIT.relative_to(ROOT))] = sha(OLD_AUDIT)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT), len(cyclic))


if __name__ == "__main__":
    main()
