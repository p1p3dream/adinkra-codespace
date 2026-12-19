#!/usr/bin/env python3
"""Exact two-copy reduced-left type16 N2 correction and Fhat row probe."""
from __future__ import annotations

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade18_h3_type768_highest as algebra
import p06_grade24_h3_type768_highest_gate as abstract
import p06_grade24_h3_type768_physical_source as adapter
import p06_grade24_h3_f1_probe as base
import p06_grade24_h3_right_q_type768_probe as gate
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-selector-n2-left16-probe.json"
TARGET = (1, 1, 1, 1)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gaussian(value: complex) -> tuple[int, int]:
    assert value.real == int(value.real) and value.imag == int(value.imag)
    return int(value.real), int(value.imag)


def radial_w2(a: int, b: int, state: int) -> dict[int, int]:
    assert a < b
    out = defaultdict(int)
    first, mid = cd.prime_act(b, state)
    if first:
        second, target = cd.prime_act(a, mid)
        if second:
            out[target] += first * second
    contraction = cd.radial_b(a, b)
    if contraction:
        out[state] -= contraction
    return {state: value for state, value in out.items() if value}


def main() -> None:
    columns = [(v, a, b, c)
               for v in range(9) for a in range(16)
               for b in range(16) for c in range(b + 1, 16)
               if tuple(abstract.vw(v)[i] + abstract.sw(a)[i]
                        + abstract.sw(b)[i] + abstract.sw(c)[i]
                        for i in range(4)) == TARGET]
    assert len(columns) == 252
    root_images = [[abstract.raise_state({key: 1}, root) for key in columns]
                   for root in range(4)]
    rows = [[image.get(key, 0) for image in block]
            for block in root_images
            for key in sorted(set().union(*(set(image) for image in block)))]
    rank, ambient_basis = algebra.rref_nullspace(rows, len(columns))
    assert rank == 248 and len(ambient_basis) == 4
    ambient = [{key: value for key, value in zip(columns, vector) if value}
               for vector in ambient_basis]
    gamma = abstract.read_gamma()
    phases, _ = abstract.phase_adapter(gamma)
    traces = [abstract.gamma_trace_highest(state, gamma, phases) for state in ambient]
    trace_keys = sorted(set().union(*(set(trace) for trace in traces)))
    trace_rank, physical_basis = algebra.rref_nullspace(
        [[trace.get(key, 0) for trace in traces] for key in trace_keys], len(ambient))
    assert trace_rank == 2 and len(physical_basis) == 2
    physical_states = []
    for combination in physical_basis:
        state = defaultdict(int)
        for coefficient, vector in zip(combination, ambient):
            for key, value in vector.items():
                state[key] += coefficient * value
        state = {key: value for key, value in state.items() if value}
        assert state and all(not abstract.raise_state(state, root) for root in range(4))
        assert not abstract.gamma_trace_highest(state, gamma, phases)
        physical_states.append(state)

    raw_s = np.array(struct.unpack_from("<2048i", adapter.PHYS.read_bytes(), 8),
                     dtype=np.int64).reshape(32, 32, 2)
    spin_frame = np.array(gamma[1], dtype=np.int64) - np.array(gamma[6], dtype=np.int64)
    spin_frame = spin_frame @ (raw_s[:, :, 0] + 1j * raw_s[:, :, 1])
    rflat = np.array(struct.unpack_from("<2048q", cd.JOIN.read_bytes(), 8 + 168),
                     dtype=np.int64).reshape(32, 32, 2)
    spin_inverse = rflat[:, :, 0] + 1j * rflat[:, :, 1]
    assert np.array_equal(spin_frame @ spin_inverse, 2 * np.eye(32))

    sources = []
    for state in physical_states:
        records = defaultdict(complex)
        for (vector, spinor, b, c), coefficient in state.items():
            for physical_vector, vector_factor in adapter.vector_numerators(vector):
                if physical_vector >= 8:
                    continue  # physical128 stores eight free screen-vector slots
                for beta in range(16):
                    spin_factor = spin_inverse[16 + beta, spinor]
                    if spin_factor:
                        key = (128 + physical_vector * 16 + beta, b, c)
                        records[key] += (coefficient * phases[spinor] * vector_factor
                                         * spin_factor * phases[b] * phases[c])
        sources.append({key: value for key, value in records.items() if value})
    assert all(sources)
    _, inverse_join = cd.read_join()
    pbw = base.load_pbw()
    inverse_index = {state: index for index, state in enumerate(pbw[0])}

    selected = {}
    for radial, target in ((33, 26898), (232, 27070), (105, 5739)):
        values = []
        for records in sources:
            fock = defaultdict(lambda: (0, 0))
            for (physical, a, b), coefficient in records.items():
                for r, factor in radial_w2(a, b, radial).items():
                    for active, value in inverse_join[physical].items():
                        key = (active << 8) | r
                        z = cd.zmul(gaussian(coefficient), value)
                        old = fock[key]
                        fock[key] = (old[0] + factor * z[0], old[1] + factor * z[1])
            fock = {key: value for key, value in fock.items() if value != (0, 0)}
            components = [{key: value[part] for key, value in fock.items() if value[part]}
                          for part in (0, 1)]
            images = [gate.left_f_after_t(component, pbw, inverse_index)[0]
                      for component in components]
            values.append({"source_support": len(fock),
                           "target_real": images[0].get(target, 0),
                           "target_imag": images[1].get(target, 0),
                           "Fhat_supports": [len(image) for image in images]})
        selected[f"radial{radial}_target{target}"] = values

    receipt = {
        "schema": "p06-fourform-selector-n2-left16-probe-v1",
        "passed": False,
        "raw_abstract_and_split_arithmetic_passed": True,
        "valid_C_sigma_inference": False,
        "valid_unit_fock_image_inference": False,
        "basis_gap": "Split (active<<8)|radial tensor states were fed directly to archived unit-Fock operators without the sealed null Spin rotor; M, N, and Fhat values are raw diagnostics only.",
        "target_doubled_highest": TARGET,
        "abstract_weight_columns": len(columns),
        "raising_rank": rank,
        "ambient_highest_multiplicity": len(ambient_basis),
        "gamma_trace_rank": trace_rank,
        "physical128_highest_multiplicity": len(physical_basis),
        "physical_highest_combination_basis": physical_basis,
        "abstract_seed_supports": [len(state) for state in physical_states],
        "typed_physical128_N2_record_supports": [len(source) for source in sources],
        "selected_Fhat_targets": selected,
        "radial_W2": "W(r_a wedge r_b)=g'_a g'_b-B_r(a,b), with exact g'=Pi g and a<b",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (adapter.PHYS, cd.JOIN, base.PBW, abstract.GAMMA)},
        "scope": "Complete two-copy abstract reduced-left Spin9 type16 highest source at N2 and typed split records. Unrotated Fhat rows are invalid as unit-Fock image certificates, and C_sigma typing remains open. Right-spectator coupling remains open.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
