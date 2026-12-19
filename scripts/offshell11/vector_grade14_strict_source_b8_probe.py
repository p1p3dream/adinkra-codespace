#!/usr/bin/env python3
"""Exact modular B8 action on a bounded strict-vector source component."""

from __future__ import annotations

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import vector_grade14_strict_source_q_screen as q
import vector_grade14_odd16_n2_probe as raw
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

OUT = ROOT / "results/direct_splitting_grade14_strict_source_b8_20261031/receipt.json"


def b8_terms():
    receipt = json.loads((cd.WEYL / "receipt.json").read_text())
    result = defaultdict(int)
    for vector in (1, 6):
        blob = (cd.WEYL / f"physical-vector-{vector:02d}.bin").read_bytes()
        if hashlib.sha256(blob).hexdigest() != receipt["binary_payload_sha256_by_physical_vector"][str(vector)]:
            raise AssertionError("B8 Weyl input drift")
        version, index, count, denominator, degree = struct.unpack_from("<IIIII", blob, 8)
        if (version, index, denominator, degree) != (1, vector, 130, 7):
            raise AssertionError("B8 Weyl header")
        for j in range(count):
            _, mask, coefficient = struct.unpack_from("<BIq", blob, 28 + 13 * j)
            result[mask] += coefficient
    return [(mask, value % q.P) for mask, value in result.items() if value % q.P]


def act_word(mask, state, t):
    f, r = state >> 8, state & 255
    scale = 1
    for generator in range(31, -1, -1):
        if not mask & (1 << generator):
            continue
        mapped, sign = t[generator]
        scale *= sign
        if mapped < 16:
            scale *= -1 if f.bit_count() & 1 else 1
            step, r = cd.prime_act(mapped, r)
        else:
            step, f = cd.g_act(mapped - 16, f)
        scale *= step
        if not scale:
            return 0, 0
    return (f << 8) | r, scale


def b8_apply(v, terms, t):
    out = {}
    inv130 = pow(130, -1, q.P)
    for mask, coefficient in terms:
        for state, value in v.items():
            target, step = act_word(mask, state, t)
            if step:
                updated = (out.get(target, 0) + coefficient * value * step) % q.P
                if updated:
                    out[target] = updated
                elif target in out:
                    del out[target]
    return {k: v * inv130 % q.P for k, v in out.items()}


def linear(v, scale, w, factor):
    out = {k: scale * x % q.P for k, x in v.items() if scale * x % q.P}
    for k, x in w.items():
        y = (out.get(k, 0) + factor * x) % q.P
        if y:
            out[k] = y
        elif k in out:
            del out[k]
    return out


def main():
    for path, digest in ((cd.GAMMA, cd.GAMMA_SHA), (cd.SCREEN, cd.SCREEN_SHA),
                         (cd.JOIN, cd.JOIN_SHA), (cd.WEYL / "receipt.json", cd.WEYL_SHA)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise AssertionError(f"input drift {path}")
    t = cd.charge_dual()
    terms = b8_terms()
    channels = raw.source_channels(t)
    _, inverse_columns = cd.read_join()
    rows = []
    complement = 1536 * pow(13, -1, q.P) % q.P
    selected_672 = -8448 * pow(13, -1, q.P) % q.P
    random_q3 = q.q_project({59294: 1}, 3)
    if not random_q3:
        raise AssertionError("mixed-branch q3 control vanished")
    first = b8_apply(random_q3, terms, t)
    branch_672 = linear(first, 1, random_q3, -complement)
    if not branch_672 or linear(b8_apply(branch_672, terms, t), 1,
                                branch_672, -selected_672):
        raise AssertionError("scaled B8 two-eigenvalue calibration failed")
    for channel in range(2):
        for vector in range(9):
            for dual in (0, 7, 15, 31, 63, 127, 255):
                source = q.source_component(channels[channel], vector, dual, inverse_columns)
                selected = q.q_project(source, 3)
                if not selected:
                    continue
                result = b8_apply(selected, terms, t)
                commutation = q.q_apply(q.q_apply(result))
                commutation = linear(commutation, 1, result, -9)
                if commutation:
                    raise AssertionError("B8 does not preserve q-squared-9 sector")
                residual = linear(result, 1, selected, -complement)
                rows.append({"channel": channel, "vector": vector, "dual_column": dual,
                             "source_support": len(selected),
                             "b8_support": len(result),
                             "scaled_b8_minus_960_support": len(residual),
                             "first_residual": None if not residual else
                             [*divmod(min(residual), 256), residual[min(residual)]]})
    receipt = {"schema": "direct-splitting-grade14-strict-source-b8-probe-v2",
               "passed": bool(rows), "modulus": q.P, "b8_weyl_terms": len(terms),
               "grade14_L_to_old_B8_normalization": "old B8=(65/8)*L(p,p)",
               "scaled_complement_eigenvalue": "1536/13=(8/65)*960",
               "scaled_672_eigenvalue": "-8448/13=(8/65)*(-5280)",
               "mixed_branch_control_support": len(branch_672),
               "rows": rows,
               "boundary": "All 72 nonzero q3 slices in the specified 126-slice component/dual-column screen, exact modular B8 residuals at p²=1 only. The 8/65 normalization is supported by the mixed-branch polynomial control, but zero modulo one prime is not a characteristic-zero identity; full 256-column source kernel and M_sigma action remain open."}
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "terms": len(terms), "rows": len(rows),
                      "nonzero_residuals": sum(bool(x["scaled_b8_minus_960_support"]) for x in rows),
                      "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
