#!/usr/bin/env python3
"""Seal typed four-form raw-source membership and its null-DVR transfer."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

from p06_curvature_fourform_typed_unit_gate import exterior_wedge
from p06_curvature_fourform_theta28_scalar_gate import sign

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
RUN = BASE / "curvature-fourform-raw-membership-v1"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def metric(a: int) -> int:
    return 1 if ((a & 21).bit_count() + a.bit_count()) & 1 else -1


def reverse32(mask: int) -> int:
    return int(f"{mask:032b}"[::-1], 2)


def payload(path: Path) -> dict[int, int]:
    b = path.read_bytes()
    assert b[:8] == b"P06PSGH1"
    count = struct.unpack_from("<I", b, 8)[0]
    assert len(b) == 12 + 12 * count
    rows = [struct.unpack_from("<Iq", b, 12 + 12 * i) for i in range(count)]
    assert rows == sorted(rows) and len(dict(rows)) == count
    return dict(rows)


source30 = {(1 << 30) | (1 << 31): -16}
source28: dict[int, int] = {}
for a in range(16):
    pair = (1 << a) | (1 << (31 - a))
    for mask, coeff in source30.items():
        w, out = exterior_wedge(pair, mask)
        if w:
            source28[out] = source28.get(out, 0) + sign(a) * w * coeff
source28 = {mask: value for mask, value in source28.items() if value}
assert len(source28) == 14


def to_theta(formal: dict[int, int]) -> dict[int, int]:
    result = {}
    for mask, value in formal.items():
        theta = reverse32(mask)
        degree = mask.bit_count()
        factor = -1 if (degree * (degree - 1) // 2) & 1 else 1
        for a in range(32):
            if theta & (1 << a):
                factor *= metric(a if a < 16 else 31 - a)
        result[theta] = value * factor
    return result


gamma30 = BASE / "actual-image-curvature-fourform-typed-gamma30-payload.bin"
gamma28 = BASE / "actual-image-curvature-fourform-typed-gamma28-payload.bin"
mutant = BASE / "actual-image-curvature-fourform-typed-gamma28-mutant.bin"
assert payload(gamma30) == to_theta(source30)
assert payload(gamma28) == to_theta(source28)
mut = payload(mutant)
base = payload(gamma28)
assert list(mut) == list(base) and sum(mut[k] != base[k] for k in base) == 1
first = next(k for k in base if mut[k] != base[k])
assert mut[first] == base[first] + 1

reports = {}
files = [gamma30, gamma28, mutant, ROOT / "cuda/p06_curvature_fourform_raw_membership_v1.cu",
         ROOT / "cuda/primitive_scalar_pbw_rectangular_v1.cuh",
         ROOT / "results/primitive_scalar_pbw_v2/device.json.bin",
         ROOT / "results/momentum_quartic_scalar_spectrum_v1/device.json.bin"]
for name, basefile, grade, raw, maxraw, nvalue in (
    ("gamma30", "normal.json", 2, 16384, 16, -33280),
    ("gamma28", "theta28.json", 4, 12952, 224, -199680),
):
    paths = [RUN / basefile] + [RUN / f"{name}-{mode}.json" for mode in ("replay", "memcheck", "synccheck")]
    files.extend(paths)
    values = [path.read_bytes() for path in paths]
    assert values[0] == values[1] == values[2] == values[3]
    report = json.loads(values[0])
    assert report["passed"] and report["source_grade"] == grade and report["target_weight"] == [2, 2, 2, 2, 0]
    assert report["matrix_cells"] == report["matrix_checks"] == 1312584 and report["max_block"] == 222
    assert report["raw_nonzero"] == raw and report["raw_max_abs"] == maxraw
    assert report["membership_nonzero"] == [0, 0, 24128]
    assert report["membership_first_cell"] == [4294967295, 4294967295, 10607]
    assert report["membership_first_value"] == [0, 0, nvalue]
    assert report["image_nonzero"] == 80
    for mode in ("memcheck", "synccheck"):
        log = RUN / f"{name}-{mode}.log"
        assert "ERROR SUMMARY: 0 errors" in log.read_text()
        files.append(log)
    reports[name] = report

mutation = json.loads((RUN / "mutation.json").read_text())
assert mutation["membership_nonzero"] == [0, 0, 24128]
assert mutation["membership_first_value"] == [0, 0, -197600]
assert mutation["image_max_abs"] != reports["gamma28"]["image_max_abs"]
files.append(RUN / "mutation.json")

seal = {
    "schema": "p06-curvature-fourform-raw-membership-seal-v1",
    "passed": True,
    "source": "Typed A330 upper highest, theta30 Z and theta28 L wedge Z; exact theta-to-D reversal verified",
    "reference_nonnull_momentum": "p=z",
    "reference_A": "v1 wedge v2 wedge v3 wedge v4, pure transverse Spin10 Lambda4 dimension210",
    "constraint_result": "In the selected degree-plus-two Fock block, M_plus and M_minus vanish and N_old is nonzero on both raw source maps",
    "coverage": "One exact target Fock block with active-state degree shift +2 and weight shift (2,2,2,2,0), not the complete ambient operator",
    "gamma30_N_old": {"nonzero_cells": 24128, "first_cell": 10607, "first_value": -33280},
    "gamma28_N_old": {"nonzero_cells": 24128, "first_cell": 10607, "first_value": -199680},
    "four_mode_byte_identical": True,
    "sanitizer_errors": 0,
    "mutation": {"theta_mask": first, "coefficient_before": base[first], "coefficient_after": mut[first],
                 "N_old_first_value_before": -199680, "N_old_first_value_after": -197600},
    "null_DVR_transfer": "At p(s)=v1+s w1, p(s)^2=s and the transverse projection of v1 is (v1-s w1)/2. Thus A has nonzero transverse Lambda4 component over Frac(O). Since each Lorentz-equivariant N_old composed with the raw source map is nonzero on the irreducible Spin10 Lambda4 at p=z, it is injective on that summand for every nonnull p. Longitudinal Lambda3 cannot cancel the inequivalent Lambda4 image. Both raw sources therefore fail N_old over O on this fixed null deformation.",
    "scope": "A nonzero N_old entry in one exact target Fock block excludes raw theta30 Z and raw theta28 L wedge Z source maps from either C_sigma branch, globally and over the fixed split null DVR. The listed nonzero counts are block counts, not full operator support. Scalar-isotypic projection, a constrained correction, a different source channel, and the full curvature-to-selector map remain open.",
    "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in files},
}
target = RUN / "seal.json"
target.write_text(json.dumps(seal, indent=2, sort_keys=True) + "\n")
print(sha(target))
