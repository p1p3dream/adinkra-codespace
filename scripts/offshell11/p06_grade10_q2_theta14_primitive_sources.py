#!/usr/bin/env python3
"""Three primitive grade-ten q2 theta14 longitudinal source streams."""

import hashlib
import json
import math
import struct
import sys
from collections import Counter, defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
P06 = ROOT / "docs/11d-offshell-work/P06"
ARCHIVE = ROOT / "data/eleven_dimensional_spinor_bridge"
OUT = P06 / "actual-image-curvature-fourform-grade10-q2-theta14-primitive-sources.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def descend_pbw(seed, expression, source_step):
    denominator = math.lcm(*(den for _, _, den in expression))
    remaining = Counter(tuple(path[:depth]) for path, _, _ in expression
                        for depth in range(1, len(path) + 1))
    cache = {(): seed}
    out = defaultdict(int)
    for path, numerator, divisor in expression:
        path = tuple(path)
        for depth in range(1, len(path) + 1):
            prefix = path[:depth]
            if prefix not in cache:
                cache[prefix] = source_step(cache[prefix[:-1]], prefix[-1], False)
        for mask, value in cache[path].items():
            out[mask] += numerator * (denominator // divisor) * value
        for depth in range(len(path), 0, -1):
            prefix = path[:depth]
            remaining[prefix] -= 1
            if not remaining[prefix]:
                del cache[prefix]
    return {mask: value for mask, value in out.items() if value}, denominator


def main():
    from generate_level18_direct_kernels import half_groups, highest, weight_basis
    from p06_psi_gamma_traceless_highest import source_step
    from p06_grade20_q3_20100_longitudinal_export import fifth
    from p06_grade12_cyclic_generic import to_cuda

    old_00010_path = P06 / "actual-image-curvature-fourform-grade12-q2-theta16-00010-copies.json"
    old_10100_path = P06 / "actual-image-curvature-fourform-grade12-q2-theta16-10100-hook.json"
    recipe_path = P06 / "actual-image-a3-q1-hook-transverse-pbw.json"
    old_00010, old_10100, recipe = [json.loads(p.read_text()) for p in
                                    (old_00010_path, old_10100_path, recipe_path)]
    assert old_00010["passed"] and old_10100["passed"]
    assert recipe["target_weight_doubled"] == [2, 2, 2, 0, 0]
    specs = [("00010", copy) for copy in (1, 2)] + [("10100", None)]
    entries = []
    state_by_name = {}
    for label, copy in specs:
        basis = weight_basis(14, highest(label), half_groups(0), half_groups(16))
        suffix = f"_{copy}" if copy is not None else ""
        archive = ARCHIVE / f"level14_{label}_highest_weight_kernel{suffix}.i16le"
        blob = archive.read_bytes()
        assert len(blob) == 2 * len(basis)
        values = struct.unpack("<" + "h" * len(basis), blob)
        seed = {mask: value for mask, value in zip(basis, values) if value}
        assert seed and all(not source_step(seed, root, True) for root in range(5))
        if label == "00010":
            state = source_step(source_step(seed, 3, False), 4, False)
            denominator = 1
        else:
            state, denominator = descend_pbw(
                seed, recipe["pbw_expression"], source_step)
        assert state and all(not source_step(state, root, True) for root in range(4))
        assert not fifth(state)
        divisor = math.gcd(*state.values())
        state = {mask: value // divisor for mask, value in state.items()}
        formal, phases = to_cuda(state, 14)
        name = f"q2-theta14-{label}" + (f"-copy{copy}" if copy is not None else "")
        path = P06 / f"actual-image-curvature-fourform-grade10-{name}-longitudinal.bin"
        assert not path.exists(), f"Refusing to overwrite {path}"
        path.write_bytes(b"P06PSGH1" + struct.pack("<I", len(formal)) +
                         b"".join(struct.pack("<Iq", mask, value)
                                  for mask, value in sorted(formal.items())))
        state_by_name[name] = state
        entries.append({"name": name, "archive": str(archive.relative_to(ROOT)),
                        "archive_sha256": sha(archive), "source_weight_basis_columns": len(basis),
                        "highest_support": len(seed), "D5_support": len(state),
                        "D5_divisor": divisor, "PBW_denominator": denominator,
                        "cyclic_phase": phases, "formal_degree": 18,
                        "payload": str(path.relative_to(ROOT)), "payload_sha256": sha(path)})
        print(name, len(seed), len(state), len(formal), phases, flush=True)
    one, two = [state_by_name[f"q2-theta14-00010-copy{copy}"] for copy in (1, 2)]
    witness = next((mask, one.get(mask, 0), two.get(mask, 0))
                   for mask in sorted(set(one) | set(two))
                   if bool(one.get(mask, 0)) != bool(two.get(mask, 0)))
    report = {
        "schema": "p06-grade10-q2-theta14-primitive-sources-v1",
        "passed": True,
        "entries": entries,
        "two_copy_independence_witness": list(witness),
        "physical_field_projection": "Regular U i_p at p=z and A=z wedge B gives i_p A=B. The same 00010 and 10100 transverse source Clebsch and free Hom scales as archived grade12 q2.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (old_00010_path, old_10100_path, recipe_path)},
        "scope": "Three primitive q2 theta14 positive-source/cyclic streams. Reuses archived field Clebsch; null split jets, C_sigma, Fhat, and selector untested.",
    }
    assert not OUT.exists(), f"Refusing to overwrite {OUT}"
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), flush=True)


if __name__ == "__main__":
    main()
