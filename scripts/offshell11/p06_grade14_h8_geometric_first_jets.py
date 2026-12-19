#!/usr/bin/env python3
"""Exact three small s-dressed geometric first-h8 split jets."""
from __future__ import annotations

import hashlib
import json
import struct
import subprocess
from pathlib import Path

import numpy as np

from p06_grade14_first_hook_common_jets import transform
from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_grade24_h3_f1_probe import GAMMA
from p06_psi_gamma_traceless_highest import source_step

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
EXE = ROOT / "results/p06_grade14_filtered_rotor_generic"
OUT = P06 / "actual-image-curvature-fourform-grade14-h8-geometric-first-jets.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path, magic):
    blob = path.read_bytes()
    assert blob[:8] == magic
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * n
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(n))


def write(path, magic, state):
    path.write_bytes(magic + struct.pack("<I", len(state)) +
                     b"".join(struct.pack("<Iq", m, v) for m, v in sorted(state.items())))


def main():
    gb = GAMMA.read_bytes()
    assert gb[:8] == b"SQPGATE1"
    g = np.frombuffer(gb, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    inverse = np.eye(32, dtype=np.int64) - g[0] @ (g[1] + g[6])
    opts = {i: [(j, int(inverse[j, i])) for j in range(32) if inverse[j, i]] for i in range(32)}
    options = P06 / "actual-image-curvature-fourform-grade14-q1-h8-inverse-rotor-options.bin"
    packed = []
    for i in range(32):
        choices = opts[i]
        assert len(choices) == 2
        packed.extend((*next(x for x in choices if x[0] < 16),
                       *next(x for x in choices if x[0] >= 16)))
    assert options.read_bytes() == struct.pack("<128i", *packed)
    entries = []
    for name, theta, degree, radial, s_order in (
            ("q3-theta20-00100", 20, 12, 6, 1),
            ("q5-theta24-00100", 24, 8, 4, 2),
            ("q7-theta28-00100", 28, 4, 2, 3)):
        gpu_path = P06 / f"actual-image-curvature-fourform-grade14-{name}-longitudinal.bin"
        gpu = read(gpu_path, b"P06PSGH1")
        positive = reconstruct(gpu, theta, -1)
        for root in (2, 1, 0):
            positive = source_step(positive, root, False)
        formal = formal_from_theta(positive, theta)
        assert formal and all(mask.bit_count() == degree for mask in formal)
        formal_path = P06 / f"actual-image-curvature-fourform-grade14-{name}-common-formal.bin"
        write(formal_path, b"P06F14I1", formal)
        sample = dict(list(sorted(formal.items()))[:8])
        sample_path = P06 / f"actual-image-curvature-fourform-grade14-{name}-h8-rotor-sample.bin"
        sample_out = P06 / f"actual-image-curvature-fourform-grade14-{name}-h8-rotor-sample-out.bin"
        write(sample_path, b"P06F14I1", sample)
        subprocess.run([str(EXE), str(sample_path), str(options), str(sample_out), str(radial)],
                       check=True, capture_output=True)
        expected = {m: v for m, v in transform(sample, opts).items() if (m & 65535).bit_count() == radial}
        assert read(sample_out, b"P06F14O1") == expected
        numerator_path = P06 / f"actual-image-curvature-fourform-grade14-{name}-common-h8-rotor-numerator.bin"
        run = subprocess.run([str(EXE), str(formal_path), str(options), str(numerator_path), str(radial)],
                             check=True, capture_output=True, text=True)
        numerator = read(numerator_path, b"P06F14O1")
        assert numerator and all((m & 65535).bit_count() == radial and m.bit_count() == degree for m in numerator)
        assert all(v % 2 == 0 for v in numerator.values())
        actual = {m: v // 2 for m, v in numerator.items()}
        payload = P06 / f"actual-image-curvature-fourform-grade14-{name}-common-h8-split.bin"
        write(payload, b"P06H14J1", actual)
        entries.append({"name": name, "theta_degree": theta, "formal_degree": degree,
                        "radical_degree": radial, "s_order": s_order, "height": 8,
                        "common_parameter_factor": "1/2 from i_p(w1 wedge B)=B/2",
                        "gpu_sha256": sha(gpu_path), "positive_D5_terms": len(positive),
                        "formal_terms": len(formal), "split_h8_terms": len(actual),
                        "first_cell": list(min(actual.items())), "sample_output_sha256": sha(sample_out),
                        "full_run": run.stdout.strip(), "formal_sha256": sha(formal_path),
                        "numerator_sha256": sha(numerator_path),
                        "payload": str(payload.relative_to(ROOT)), "payload_sha256": sha(payload)})
        print(name, len(actual), run.stdout.strip(), flush=True)
    receipt = {"schema": "p06-grade14-h8-geometric-first-jets-v1", "passed": True,
               "common_parameter": "A'=w1 wedge (v2 wedge v3 wedge v4), i_p A'=B/2",
               "entries": entries, "gamma_sha256": sha(GAMMA), "options_sha256": sha(options),
               "compiled_sha256": sha(EXE),
               "scope": "Three exact s-dressed geometric first-h8 split source jets; q1 two-copy and higher jets of six h6 channels remain separate. No target or selector claim."}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
