#!/usr/bin/env python3
"""Independent paired-source ABI and full j2 zero/mutation scan."""
from __future__ import annotations

import gzip
import hashlib
import itertools
import json
import struct
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
ABSTRACT = BASE / "theta8_leading_28term_abstract_k3_84p.bin.gz"
SOURCE = BASE / "theta8_leading_28term_physical_k3_84p.bin"
ACTION = BASE / "theta8_leading_projected_actions.bin"
NORMAL = BASE / "theta8_leading_28term_full_j2_cpu.bin"
MUTATED = BASE / "theta8_leading_28term_full_j2_cpu_mutated.bin"
OUT = BASE / "theta8_leading_28term_full_j2_independent_audit.json"
PRIMARY = BASE / "theta8_leading_28term_full_j2_cpu_receipt.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def bits(mask: int):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def mul(x, y):
    return x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def source_abi() -> tuple[int, int, tuple[int, int, int, int]]:
    g, c, _ = scalar.frame()
    phase = json.loads((ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json").read_text())["abstract_spinor_phase_from_physical"]
    spinor = image.spinor_maps(g, c, phase, cd.charge_dual())
    exts = list(itertools.combinations(range(9), 3))
    index = {ext: i for i, ext in enumerate(exts)}
    forms = {ext: i for i, ext in enumerate(itertools.combinations(range(11), 4))}
    lifted = [None] * len(exts)
    for physical_ext in exts:
        paired, inverse_gram = image.inverse_form_metric(physical_ext)
        i = index[paired]
        assert lifted[i] is None
        lifted[i] = [(forms[form], image.gaussian(inverse_gram * coefficient))
                     for form, coefficient in image.vector_transport(physical_ext, "84p").items()]
    assert all(item is not None for item in lifted)
    with gzip.open(ABSTRACT, "rb") as source, SOURCE.open("rb") as physical:
        assert source.read(8) == b"TH8ABS01"
        abstract_count, dimension, scale = struct.unpack("<IIq", source.read(16))
        assert (abstract_count, dimension, scale) == (863488, 84, 1)
        assert physical.read(8) == b"TH8PHY01"
        physical_count, = struct.unpack("<Q", physical.read(8))
        assert physical_count == 6817664
        seen = 0
        first = None
        paired_nontrivial = 0
        for _ in range(abstract_count):
            key, coefficient = struct.unpack("<Qq", source.read(16))
            abstract_ext = key >> 32
            radical = (key >> 16) & 65535
            active = key & 65535
            mapped = [spinor[0][i] for i in bits(radical)] + [spinor[1][i] for i in bits(active)]
            labels = [i for i, _ in mapped]
            orientation = image.sign(labels)
            assert orientation
            mask = sum(1 << i for i in labels)
            spin_phase = (orientation, 0)
            for _, value in mapped:
                spin_phase = mul(spin_phase, value)
            physical_ext = tuple(sorted(8-i for i in exts[abstract_ext]))
            paired_nontrivial += physical_ext != exts[abstract_ext]
            for form, external in lifted[abstract_ext]:
                phase_coeff = mul(spin_phase, external)
                expected = (form, mask, coefficient * phase_coeff[0],
                            coefficient * phase_coeff[1])
                actual = struct.unpack("<IIii", physical.read(16))
                assert actual == expected
                if first is None:
                    first = actual
                seen += 1
        assert seen == physical_count and source.read(1) == physical.read(1) == b""
    assert paired_nontrivial > 0
    return abstract_count, seen, first, paired_nontrivial


def derivative_of_first(first: tuple[int, int, int, int]) -> dict[int, tuple[int, int]]:
    form, mask, _, _ = first
    blob = ACTION.read_bytes()
    assert blob[:8] == b"TH8ACT01"
    shape = struct.unpack_from("<III", blob, 8)
    assert shape == (330, 32, 11)
    assert len(blob) == 20 + 330 * 32 * 11 * 4
    expected = {}
    for beta in bits(mask & 65535):
        sign = -1 if (mask & ((1 << beta)-1)).bit_count() & 1 else 1
        target = mask ^ (1 << beta)
        for j in range(11):
            a, alpha, real, imag = struct.unpack_from("<BBbb", blob, 20 + ((form*32+beta)*11+j)*4)
            key = (a << 37) | (alpha << 32) | target
            assert key not in expected
            expected[key] = (sign * real, sign * imag)
    assert len(expected) == 33
    return expected


def scan_output(path: Path, expected: dict[int, tuple[int, int]] | None):
    with path.open("rb") as stream:
        assert stream.read(8) == b"TH8OUT01"
        count, = struct.unpack("<Q", stream.read(8))
        assert count == 2844160
        prior = -1
        nonzero = 0
        seen = set()
        for _ in range(count):
            key, real, imag = struct.unpack("<Qqq", stream.read(24))
            assert key > prior
            prior = key
            assert ((key & 0xffffffff) & 65535).bit_count() == 2
            pair = (real, imag)
            wanted = expected.get(key, (0, 0)) if expected is not None else (0, 0)
            assert pair == wanted
            if pair != (0, 0):
                nonzero += 1
                seen.add(key)
        assert stream.read(1) == b""
    if expected is not None:
        assert seen == set(expected) and nonzero == 33
    else:
        assert nonzero == 0
    return count, nonzero


def main():
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"] and primary["normal"]["nonzero_keys"] == 0
    assert primary["mutated"]["nonzero_keys"] == 33
    abstract_count, source_count, first, paired_nontrivial = source_abi()
    assert first is not None
    normal = scan_output(NORMAL, None)
    mutated = scan_output(MUTATED, derivative_of_first(first))
    report = {
        "schema": "direct-splitting-fourform330-theta8-full-j2-independent-audit-v1",
        "passed": True,
        "all_abstract_to_physical_records_paired_exactly": abstract_count,
        "abstract_records_with_nonself_external_pairing": paired_nontrivial,
        "all_physical_source_records_exactly_replayed": source_count,
        "normal_target_keys_zero": normal[0],
        "one_record_mutation_exact_nonzero_keys": mutated[1],
        "primary_sha256": sha(PRIMARY),
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                         (ABSTRACT, SOURCE, ACTION, NORMAL, MUTATED, PRIMARY)},
        "scope": "Exact paired external-metric physical source ABI and full radical-degree-two projected-D output zero for one fixed 28-term theta8 source. Other radical target grades and full source-kernel classification remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
