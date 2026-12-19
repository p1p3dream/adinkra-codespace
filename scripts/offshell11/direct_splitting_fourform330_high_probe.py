#!/usr/bin/env python3
"""Exact incoming high-16 probe for the p-wedged 84 of a strict 330 parent."""
import hashlib
import itertools
import json
import struct
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import form165_strict_odd16_leading_probe as old165
import vector_grade14_odd16_n2_probe as raw
import vector_grade14_strict_source_high_row_exact as high
import vector_grade14_strict_source_longitudinal_v1 as longitudinal
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
from vector_grade14_weyl_reduction import pairing

OUT = ROOT / "results/direct_splitting_fourform330_high_20261031/receipt.json"
TRIPLES = list(itertools.combinations(range(9), 3))
PAIRS = list(itertools.combinations(range(9), 2))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gamma_screen():
    g = np.array(struct.unpack_from("<11264h", cd.GAMMA.read_bytes(), 72),
                 dtype=np.int64).reshape(11, 32, 32)
    charge = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        charge[a, 31 - a] = -1 if (a & 21).bit_count() & 1 else 1
    screen = json.loads(cd.SCREEN.read_text())["physical_to_canonical_screen"]
    h = [sum(complex(*phase) * g[int(axis)] for axis, phase in item.items())
         for item in screen]
    return g, charge, h


def source_coupling_covariance(gamma):
    mats = []
    for monomial in gamma:
        m = np.zeros((16, 16), dtype=complex)
        for column, (row, value) in enumerate(monomial):
            m[row, column] = complex(*value)
        mats.append(m)
    coupling = {triple: mats[triple[2]] @ mats[triple[1]] @ mats[triple[0]]
                for triple in TRIPLES}
    index = {triple: n for n, triple in enumerate(TRIPLES)}
    checks = 0
    mutation_detected = False
    for r, s in PAIRS:
        generator = mats[r] @ mats[s]
        for alpha in range(16):
            lhs = np.array([generator @ coupling[t][:, alpha] for t in TRIPLES])
            for n, triple in enumerate(TRIPLES):
                for slot, old in enumerate(triple):
                    if old not in (r, s):
                        continue
                    new = s if old == r else r
                    ordered = list(triple)
                    ordered[slot] = new
                    if len(set(ordered)) != 3:
                        continue
                    sign = -1 if sum(ordered[i] > ordered[j] for i in range(3)
                                     for j in range(i + 1, 3)) & 1 else 1
                    lhs[index[tuple(sorted(ordered))]] += (-2 if old == r else 2) * sign * coupling[triple][:, alpha]
            rhs = np.array([coupling[t] @ generator[:, alpha] for t in TRIPLES])
            if not np.array_equal(lhs, rhs):
                raise AssertionError(f"84 source covariance {(r,s,alpha)}")
            checks += 84 * 16
            if (r, s, alpha) == (0, 1, 0):
                wrong_generator = mats[s] @ mats[r]
                wrong_rhs = np.array([coupling[t] @ wrong_generator[:, alpha] for t in TRIPLES])
                mutation_detected = not np.array_equal(lhs, wrong_rhs)
    if not mutation_detected:
        raise AssertionError("source Lie sign mutation undetected")
    return coupling, checks, mutation_detected


def operators(t):
    g, charge, h = gamma_screen()
    result = {}
    matrices = {}
    for triple in TRIPLES:
        i, j, k = triple
        bilinear = charge @ g[1] @ h[i] @ h[j] @ h[k]
        matrices[triple] = bilinear
        if not np.array_equal(bilinear.T, -bilinear):
            raise AssertionError("C Gamma4 skewness")
        if np.any(bilinear[:16, :]) or np.any(bilinear[16:, :16]):
            raise AssertionError("not a pure active bivector")
        words = {}
        for old_a in range(16, 32):
            for old_b in range(old_a + 1, 32):
                if not bilinear[old_a, old_b]:
                    continue
                aa, sa = t[old_a]
                bb, sb = t[old_b]
                coeff = cd.zscale(old165.zint(bilinear[old_a, old_b]), sa * sb)
                if aa > bb:
                    aa, bb = bb, aa
                    coeff = cd.zscale(coeff, -1)
                if not (16 <= aa < bb):
                    raise AssertionError("charge-dual active block")
                metric, degree = pairing(aa, bb)
                if degree:
                    raise AssertionError("active metric depends on s")
                words[(aa - 16, bb - 16)] = (coeff, metric)
        if len(words) != 8:
            raise AssertionError("operator support")
        result[triple] = words
    checks = 0
    opposite_null_block_checks = 0
    g, charge, h = gamma_screen()
    for triple in TRIPLES:
        i, j, k = triple
        correction = charge @ g[6] @ h[i] @ h[j] @ h[k]
        if np.any(correction[:16, 16:]) or np.any(correction[16:, :]):
            raise AssertionError("opposite-null correction reaches leading N2 block")
        opposite_null_block_checks += 1024
    index = {triple: n for n, triple in enumerate(TRIPLES)}
    for r, s in PAIRS:
        generator = -(h[r] @ h[s]).T
        for triple in TRIPLES:
            lhs = generator @ matrices[triple] + matrices[triple] @ generator.T
            rhs = np.zeros((32, 32), dtype=complex)
            for slot, old in enumerate(triple):
                if old not in (r, s):
                    continue
                ordered = list(triple)
                ordered[slot] = s if old == r else r
                if len(set(ordered)) != 3:
                    continue
                sign = -1 if sum(ordered[i] > ordered[j] for i in range(3)
                                 for j in range(i + 1, 3)) & 1 else 1
                rhs += (-2 if old == r else 2) * sign * matrices[tuple(sorted(ordered))]
            if not np.array_equal(lhs, rhs):
                raise AssertionError(f"84 operator covariance {(r,s,triple)}")
            checks += 1024
    return result, checks, opposite_null_block_checks


def main():
    for path, digest in ((cd.GAMMA, cd.GAMMA_SHA), (cd.SCREEN, cd.SCREEN_SHA),
                         (cd.SERIES, cd.SERIES_SHA), (cd.JOIN, cd.JOIN_SHA),
                         (old165.SOURCE_THEOREM, old165.SOURCE_THEOREM_SHA),
                         (old165.SOURCE_COVARIANCE, old165.SOURCE_COVARIANCE_SHA)):
        if sha(path) != digest:
            raise AssertionError(f"bound input drift {path}")
    t = cd.charge_dual()
    ops, operator_checks, opposite_null_checks = operators(t)
    transverse = cd.read_l(t)
    _, inverse = cd.read_join()
    gamma, _ = raw.read_gamma_maps()
    coupling, source_checks, mutation_detected = source_coupling_covariance(gamma)
    needed = {}
    for triple, matrix in coupling.items():
        column = matrix[:, 0]
        entries = [(beta, old165.zint(value)) for beta, value in enumerate(column) if value]
        if len(entries) != 1:
            raise AssertionError("triple gamma not monomial")
        needed[triple] = entries[0]
    channels = {}
    for beta in sorted({entry[0] for entry in needed.values()}):
        channels[beta] = [high.act_channel(x, 44, transverse, inverse)
                          for x in raw.source_channels(t, beta)]
    outputs = [{}, {}]
    for triple, (beta, sigma) in needed.items():
        for channel in range(2):
            image = old165.act(channels[beta][channel], ops[triple])
            for key, value in image.items():
                z = raw.zmul(sigma, value)
                outputs[channel][key] = raw.zadd(outputs[channel].get(key, (0, 0)), z)
    outputs = [{key: value for key, value in output.items() if value != (0, 0)}
               for output in outputs]
    projected = [high.project6(output) for output in outputs]
    witness = longitudinal.first_rank_two(projected)
    report = {
        "schema": "direct-splitting-fourform330-high-v1",
        "passed": True,
        "source": "84 p wedge Lambda3(screen9) couplings to two O-integral scalar-source K16,N2 maps y4,y2",
        "source_component_type16_in_Csigma": True,
        "source_lie_coordinate_checks": source_checks,
        "operator_lie_entry_checks": operator_checks,
        "opposite_null_block_checks": opposite_null_checks,
        "source_lie_mutation_detected": mutation_detected,
        "needed_source_spinor_columns": sorted(channels),
        "operator_terms_each": sorted(set(len(words) for words in ops.values())),
        "raw_support": [len(x) for x in outputs],
        "projected_support": [len(x) for x in projected],
        "exact_rank2_minor": witness,
        "rank_two": witness is not None,
        "bindings": {str(path.relative_to(ROOT)): sha(path) for path in (
            cd.GAMMA, cd.SCREEN, cd.SERIES, cd.JOIN,
            old165.SOURCE_THEOREM, old165.SOURCE_COVARIANCE)},
        "boundary": "Exact 84-polarization, alpha0, two-channel leading high-envelope probe only. Source-type and operator covariance are tested. Fhat intrinsic lattice transfer and the scalar-lattice comparison remain separate. No complete physical-head claim without independent audit.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "rank_two": report["rank_two"], "minor": witness}))


if __name__ == "__main__":
    main()
