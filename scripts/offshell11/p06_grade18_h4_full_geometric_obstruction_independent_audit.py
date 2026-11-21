#!/usr/bin/env python3
"""Independent exact h4 three-row obstruction after complete N3 corrections."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade18_geometric_h4_preflight as pre
import p06_grade18_h3_84_nold_independent_audit as a84
import p06_grade24_h3_f1_probe as pbw_api
import p06_grade24_h3_right_q_type768_probe as fhat_api
from p06_curvature_fourform_grade24_selector_weight_preflight import form_source, sign
from p06_grade22_common_parameter_selector_preflight import right_ftr
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
HIGHEST = P06 / "actual-image-curvature-fourform-grade18-h3-type768-highest.json"
PHASE = P06 / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
SOURCE44 = P06 / "actual-image-curvature-fourform-grade18-h3-type768-44-physical-source.json"
FULL_KERNEL = P06 / "actual-image-curvature-fourform-grade18-h3-n3-full-kernel-independent-audit.json"
PRETARGET = P06 / "actual-image-curvature-fourform-grade18-geometric-h4-preflight.json"
OUT = P06 / "actual-image-curvature-fourform-grade18-h4-full-geometric-obstruction-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def determinant(rows: list[list[int]]) -> int:
    a, b, c = rows
    return (a[0] * (b[1] * c[2] - b[2] * c[1])
            - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def fimage(source: dict[int, tuple[int, int]], pbw, inverse_index) -> dict:
    real = {key: value[0] for key, value in source.items() if value[0]}
    imag = {key: value[1] for key, value in source.items() if value[1]}
    r, _ = fhat_api.left_f_after_t(real, pbw, inverse_index) if real else ({}, 0)
    i, _ = fhat_api.left_f_after_t(imag, pbw, inverse_index) if imag else ({}, 0)
    return {key: (r.get(key, 0), i.get(key, 0)) for key in set(r) | set(i)
            if r.get(key, 0) or i.get(key, 0)}


def main() -> None:
    assert json.loads(FULL_KERNEL.read_text())["passed"]
    target = json.loads(PRETARGET.read_text())
    assert target["passed"] and target["tested_block_kernel"] == [-1176, 701, 888]
    highest = json.loads(HIGHEST.read_text())
    phases = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    triples = {triple: i for i, triple in enumerate(itertools.combinations(range(9), 3))}
    seeds = [a84.source_records(seed, phases, triples)
             for seed in highest["envelopes"]["84"]["highest_vectors"]]
    source84 = defaultdict(complex)
    for key, value in seeds[1].items():
        source84[key] -= 13 * value
    for key, value in seeds[2].items():
        source84[key] += 9 * value
    source84 = {key: value for key, value in source84.items() if value}
    source44 = {(physical, a, b, c): complex(re, im)
                for physical, a, b, c, re, im in
                json.loads(SOURCE44.read_text())["source_records"]}
    _, inverse_join = cd.read_join()
    pbw = pbw_api.load_pbw()
    inverse_state = {state: index for index, state in enumerate(pbw[0])}
    radial_support = {}
    for label, records in (("84", source84), ("44", source44)):
        nonzero = []
        for dual in range(256):
            source = a84.fock_source(records, dual, inverse_join)
            if fimage(source, pbw, inverse_state):
                nonzero.append(dual)
        radial_support[label] = nonzero
    assert radial_support == {"84": [31, 55, 191], "44": [31, 55]}
    for dual in (33, 232, 105):
        assert all(dual not in entries for entries in radial_support.values())

    joined = json.loads(pre.JOIN.read_text())
    kernel = joined["branches"]["plus"]["integer_kernel_basis"]
    raw = pbw_api.GAMMA.read_bytes()
    gamma = np.frombuffer(raw, dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    charge = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        charge[a, 31 - a] = sign(a)
    z = form_source(gamma, charge, (6, 7, 8, 9), 16)
    assert z == {(1 << 30) | (1 << 31): -16}
    formal = [pre.lift(z, 4), pre.lift(z, 2), z]
    rotor = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    unit = [pre.rotor_transform(source, rotor, 64) for source in formal]
    assert [len(source) for source in unit] == [4004, 364, 4]
    primitive = []
    for source in unit:
        _, output, _, _ = right_ftr(source, 5737, pbw, inverse_state)
        primitive.append(output.get(5739, 0))
    assert primitive == [386580480, 17571840, 0]
    third = [sum(kernel[j][index] * primitive[i]
                 for i, index in enumerate((1, 3, 5))) for j in range(3)]
    assert third == [-38060605440, -222670356480, 126411816960]
    first = target["canary_rows"]["54817_to_26898"]
    second = target["canary_rows"]["5864_to_27070"]
    det = determinant([first, second, third])
    assert det == 225237541231804872432549888000
    candidate = target["tested_block_kernel"]
    assert sum(x * y for x, y in zip(third, candidate)) == 921045565440
    report = {
        "schema": "p06-grade18-h4-full-geometric-obstruction-independent-audit-v1",
        "passed": True,
        "valid_full_selector_inference": False,
        "status": "UNDER_REVIEW",
        "common_parameter": "A'=w1 wedge v2 wedge v3 wedge v4; p=v1+s w1; i_p A'=B/2",
        "right_Q_order": "literal Fock state, right radical charge, unit source T, then archived left Fhat",
        "unit_rotor_scale": 64,
        "unit_source_supports": [len(source) for source in unit],
        "third_input": {"state": 5737, "active": 5737 >> 8, "radial": 5737 & 255,
                        "target_state": 5739, "primitive_values": primitive,
                        "geometric_row": third,
                        "survivor_value": 921045565440},
        "all_radial_duals_Fhat_correction_support": radial_support,
        "three_geometric_rows": [first, second, third],
        "three_by_three_determinant": det,
        "morita_variance": "In the inverse active Morita map a y^T tensor r, an arbitrary right-active covector y only scales the reduced left/radial column at each literal Fock input. Both complete N3 correction lines have zero Fhat output at radial duals 33,232,105, independent of y.",
        "consequence": "The h4 right-Q selector residual has rank three on the geometric constrained line space against the four-copy reduced-left type768 N3 correction ansatz only. The omitted right-active Morita spectator allows other reduced-left types, including type16, to couple to total type768. Full selector exclusion is not established.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (HIGHEST, PHASE, SOURCE44, FULL_KERNEL, PRETARGET,
                          pre.JOIN, pre.JETS, cd.JOIN, pbw_api.PBW,
                          pbw_api.GAMMA)},
        "scope": "Fixed nonzero null momentum, common old parameter A', homogeneous grade18 strict regular-G4 source family, limited four-copy reduced-left type768 correction ansatz. Raw row arithmetic is valid; full selector inference is withdrawn. No higher grade, changed parent, off-shell action or origin claim."
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
