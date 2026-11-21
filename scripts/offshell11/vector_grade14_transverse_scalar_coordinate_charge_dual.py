#!/usr/bin/env python3
"""Exact sparse leading scalar contraction for the H-frame vector parent."""

from __future__ import annotations

import hashlib
import json
import struct
import sys
from fractions import Fraction
from functools import lru_cache
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "results/direct_splitting_grade14_hframe_k9n2_dual_20261031/source.json"
SCREEN = ROOT / "results/direct_splitting_grade14_h_screen_join_20261031/receipt.json"
WEYL = ROOT / "results/direct_splitting_grade14_weyl_20261031"
WEYL_CODE = ROOT / "scripts/offshell11/vector_grade14_weyl_reduction.py"
SERIES = ROOT / "results/direct_splitting_grade14_physical_series_20261031/payload-s0.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
JOIN = ROOT / "results/constrained_construction_fock256_join_v1/normal.json.bin"
QN = ROOT / "results/constrained_construction_scalar14_qn_v1/normal.json.bin"
IMAGE = ROOT / "results/constrained_construction_scalar14_image_generator_v1/normal.json"
OUT = ROOT / "results/direct_splitting_grade14_transverse_scalar_charge_dual_20261031/receipt.json"
SOURCE_SHA = "f79978327163431cfddfa675fbbfe4fa38a1ef3ae1a1d6908d20b2aa9d6301f9"
SCREEN_SHA = "f2098e579ef966cfabdc9592e76394dda8b9d11b5176b434af44f14285038a68"
WEYL_SHA = "bd202702127f1e69d297eb83c9ce932003e60925fd185b7a3c1f8bbd6aa78b07"
WEYL_CODE_SHA = "8a409c78392ce16491e5a993f293249ec104b6923e654c4a43f98218a8081891"
SERIES_SHA = "9bac81f73553ec11ce10232cf559298379ad31b6e2e8e0b40c212732bc966de9"
GAMMA_SHA = "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b"
JOIN_SHA = "07f9205cd5c80c85d8e1955e968f0e14715d41a747cb523487857d81e3893780"

sys.path.insert(0, str(Path(__file__).resolve().parent))
from vector_grade14_weyl_reduction import weyl  # noqa: E402
QN_SHA = "2aa92464b0542bd76145bee5ac6d9f2c9be35dbcd53ec6654d5b3bc60171d8b7"
IMAGE_SHA = "023d7fe36314d8dbb2c588bd3f9916acf4c39f3e6460a7ea5022e4bbf8b31ef8"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def zadd(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    return a[0] + b[0], a[1] + b[1]


def zmul(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def zscale(a: tuple[int, int], n: int) -> tuple[int, int]:
    return a[0] * n, a[1] * n


def g_act(generator: int, state: int) -> tuple[int, int]:
    bit = generator if generator < 8 else 15 - generator
    annihilator = generator < 8
    if bool(state & (1 << bit)) != annihilator:
        return 0, state
    sign = -1 if (state & ((1 << bit) - 1)).bit_count() & 1 else 1
    if annihilator:
        metric = 1 if (bit & 5).bit_count() & 1 else -1
        sign *= 2 * metric
    return sign, state ^ (1 << bit)


def prime_act(generator: int, state: int) -> tuple[int, int]:
    coefficient, output = g_act(generator, state)
    if coefficient and output.bit_count() & 1:
        coefficient = -coefficient
    return coefficient, output


def active_word(mask: int, state: int) -> tuple[int, int]:
    coefficient = 1
    for generator in range(15, -1, -1):
        if mask & (1 << generator):
            step, state = g_act(generator, state)
            if not step:
                return 0, state
            coefficient *= step
    if state.bit_count() & 1:
        coefficient = -coefficient  # left radical r_gamma supplies active Pi
    return coefficient, state


def radial_b(a: int, b: int) -> int:
    return (-1 if (a & 5).bit_count() & 1 else 1) if a + b == 15 else 0


def radial_w3(a: int, b: int, c: int, state: int) -> dict[int, int]:
    """W(r_a wedge r_b wedge r_c), using g'=Pi g and exact B_r."""
    if len({a, b, c}) != 3:
        return {}
    output: dict[int, int] = {}

    def put(steps: tuple[int, ...], factor: int) -> None:
        if not factor:
            return
        target, value = state, factor
        for generator in reversed(steps):
            step, target = prime_act(generator, target)
            value *= step
            if not value:
                return
        output[target] = output.get(target, 0) + value

    put((a, b, c), 1)
    put((c,), -radial_b(a, b))
    put((b,), radial_b(a, c))
    put((a,), -radial_b(b, c))
    return {key: value for key, value in output.items() if value}


def read_join() -> tuple[list[dict[int, tuple[int, int]]], list[dict[int, tuple[int, int]]]]:
    blob = JOIN.read_bytes()
    if blob[:8] != b"FK256J01":
        raise AssertionError("Fock join magic")
    off = 8 + 168 + 1024 * 16
    j = struct.unpack_from("<131072q", blob, off)
    inv = struct.unpack_from("<131072q", blob, off + 65536 * 16)
    rows = []
    cols = []
    for physical in range(256):
        rows.append({f: (j[2 * (physical * 256 + f)], j[2 * (physical * 256 + f) + 1])
                     for f in range(256) if j[2 * (physical * 256 + f)]
                     or j[2 * (physical * 256 + f) + 1]})
        cols.append({f: (inv[2 * (f * 256 + physical)], inv[2 * (f * 256 + physical) + 1])
                     for f in range(256) if inv[2 * (f * 256 + physical)]
                     or inv[2 * (f * 256 + physical) + 1]})
    return rows, cols


def charge_dual() -> list[tuple[int, int]]:
    """T=C(Gamma_v1+Gamma_w1), as a signed D-label permutation."""
    blob = GAMMA.read_bytes()
    if blob[:8] != b"SQPGATE1":
        raise AssertionError("gamma magic")
    flat = struct.unpack_from("<11264h", blob, 72)
    columns = []
    for b in range(32):
        entries = []
        for a in range(32):
            charge = -1 if (a & 21).bit_count() & 1 else 1
            value = charge * (flat[1024 + 32 * (31 - a) + b]
                              + flat[6144 + 32 * (31 - a) + b])
            if value:
                entries.append((a, value))
        if len(entries) != 1 or abs(entries[0][1]) != 1:
            raise AssertionError("charge-dual map not signed permutation")
        columns.append(entries[0])
    if any(columns[columns[b][0]] != (b, columns[b][1]) for b in range(32)):
        raise AssertionError("charge-dual involution")
    if any((b < 16) != (columns[b][0] < 16) for b in range(32)):
        raise AssertionError("charge-dual null block preservation")
    return columns


def transform_mask(mask: int, t: list[tuple[int, int]]) -> tuple[int, int]:
    entries = [t[b] for b in range(32) if mask & (1 << b)]
    indices = [a for a, _ in entries]
    sign = -1 if sum(indices[i] > indices[j] for i in range(len(indices))
                     for j in range(i + 1, len(indices))) & 1 else 1
    for _, value in entries:
        sign *= value
    return sum(1 << a for a in indices), sign


def read_l(t: list[tuple[int, int]]) -> list[dict[tuple[int, int], tuple[int, int]]]:
    screen = json.loads(SCREEN.read_text())
    payload = json.loads(SERIES.read_text())
    if payload["order_in_s"] != 0 or len(payload["columns"]) != 11:
        raise AssertionError("exterior8 series shape")
    by_vector = {}
    for item in screen["physical_to_canonical_screen"]:
        for index in item:
            vector = int(index)
            if vector in by_vector:
                continue
            words: dict[tuple[int, int], int] = {}
            for mask, numerator, denominator in payload["columns"][vector]["target"]:
                integer = Fraction(130 * numerator, denominator)
                if integer.denominator != 1:
                    raise AssertionError("exterior8 integer scale")
                transformed, sign = transform_mask(mask, t)
                for word, degree, coefficient in weyl(transformed):
                    if degree:
                        continue
                    radical = word & 0xFFFF
                    if radical.bit_count() != 1:
                        raise AssertionError("T-transported L0 radical degree")
                    key = (radical.bit_length() - 1, word >> 16)
                    words[key] = words.get(key, 0) + int(integer) * sign * coefficient
            by_vector[vector] = {key: value for key, value in words.items() if value}
    result = []
    for item in screen["physical_to_canonical_screen"]:
        combined: dict[tuple[int, int], tuple[int, int]] = {}
        for key, phase in item.items():
            for word, value in by_vector[int(key)].items():
                old = combined.get(word, (0, 0))
                combined[word] = zadd(old, (value * phase[0], value * phase[1]))
        result.append({word: value for word, value in combined.items() if value != (0, 0)})
    return result


def main() -> None:
    for path, digest in ((SOURCE, SOURCE_SHA), (SCREEN, SCREEN_SHA),
                         (WEYL / "receipt.json", WEYL_SHA), (JOIN, JOIN_SHA),
                         (QN, QN_SHA), (IMAGE, IMAGE_SHA),
                         (SERIES, SERIES_SHA), (GAMMA, GAMMA_SHA),
                         (WEYL_CODE, WEYL_CODE_SHA)):
        if sha(path) != digest:
            raise AssertionError(f"input drift {path}")
    t = charge_dual()
    source = []
    for column in json.loads(SOURCE.read_text())["columns"]:
        transported = []
        for triple, a, b, re, im in column:
            aa, sa = t[a]
            bb, sb = t[b]
            sign = sa * sb
            if aa > bb:
                aa, bb, sign = bb, aa, -sign
            transported.append([triple, aa, bb, sign * re, sign * im])
        source.append(transported)
    l = read_l(t)
    rows, cols = read_join()
    if len(source) != 9 or len(l) != 9:
        raise AssertionError("source/vector dimension")

    # SC14QN01 physical trilinears are covariant in all three slots.  Raise
    # the first two slots with the pinned physical G^-1=I18/18.  At these
    # targets the second physical84 slot has identity inverse metric, and
    # only basis indices10 and11 from the saved b can contribute.
    qn = QN.read_bytes()
    if qn[:8] != b"SC14QN01":
        raise AssertionError("scalar14 physical tensor magic")
    sizes = [85184, 310464, 592704, 720896, 1376256, 1376256]
    mode4 = 7032 + 4 * sum(sizes[:4])
    p4 = memoryview(qn)[mode4:mode4 + 4 * sizes[4]].cast("i")
    p5 = memoryview(qn)[mode4 + 4 * sizes[4]:mode4 + 8 * sizes[4]].cast("i")
    join_blob = JOIN.read_bytes()
    i18_offset = 8 + 168 + 1024 * 16 + 2 * 65536 * 16 + 65536 * 4
    i18 = memoryview(join_blob)[i18_offset:i18_offset + 65536 * 4].cast("i")
    bcoeff = json.loads(IMAGE.read_text())["preimage_num"]
    if bcoeff[10:12] != [-48, 8] or bcoeff[12:14] != [48, -8]:
        raise AssertionError("scalar preimage coefficient drift")

    def b_coordinate(target: tuple[int, int, int]) -> int:
        physical_a, physical_b, physical_c = target
        if not (128 <= physical_a < 256 and 44 <= physical_b < 128
                and 128 <= physical_c < 256):
            raise AssertionError("target not BFF 84 mode")
        j, k = physical_b - 44, physical_c - 128
        cov = [bcoeff[10] * p4[(j * 128 + a) * 128 + k]
               + bcoeff[11] * p5[(j * 128 + a) * 128 + k] for a in range(128)]
        numerator = sum(i18[physical_a * 256 + 128 + a] * cov[a] for a in range(128))
        if numerator % 18:
            raise AssertionError("physical scalar variance denominator")
        return numerator // 18

    def coordinate(target: tuple[int, int, int]) -> tuple[tuple[int, int], dict]:
        physical_a, physical_b, physical_c = target
        active_row, radical_row, radical_col = rows[physical_a], rows[physical_b], cols[physical_c]

        @lru_cache(maxsize=None)
        def active(mask: int, triple: int) -> tuple[int, int]:
            total = (0, 0)
            for input_state, right in cols[44 + triple].items():
                coefficient, output_state = active_word(mask, input_state)
                left = active_row.get(output_state)
                if left is not None and coefficient:
                    total = zadd(total, zscale(zmul(left, right), coefficient))
            return total

        @lru_cache(maxsize=None)
        def radial(gamma: int, a: int, b: int) -> tuple[int, int]:
            total = (0, 0)
            for input_state, right in radical_col.items():
                for output_state, coefficient in radial_w3(gamma, a, b, input_state).items():
                    left = radical_row.get(output_state)
                    if left is not None:
                        total = zadd(total, zscale(zmul(left, right), coefficient))
            return total

        total = (0, 0)
        nonzero_products = 0
        vector_totals = []
        for vector in range(9):
            vector_total = (0, 0)
            by_radical: dict[int, list[tuple[int, tuple[int, int]]]] = {}
            for (generator, mask), coefficient in l[vector].items():
                by_radical.setdefault(generator, []).append((mask, coefficient))
            for triple, a, b, source_re, source_im in source[vector]:
                for generator, words in by_radical.items():
                    if generator in (a, b):
                        continue
                    radial_value = radial(generator, a, b)
                    if radial_value == (0, 0):
                        continue
                    for mask, coefficient in words:
                        active_value = active(mask, triple)
                        if active_value != (0, 0):
                            product = zmul(zmul(zmul((source_re, source_im), coefficient),
                                                active_value), radial_value)
                            total = zadd(total, product)
                            vector_total = zadd(vector_total, product)
                            nonzero_products += 1
            vector_totals.append(list(vector_total))
        return total, {"active_cache": active.cache_info().currsize,
                       "radial_cache": radial.cache_info().currsize,
                       "nonzero_products": nonzero_products,
                       "vector_numerators": vector_totals}

    targets = ((137, 44, 128), (136, 44, 129), (136, 45, 128), (129, 127, 128))
    computed = []
    for target in targets:
        value, stats = coordinate(target)
        computed.append({"target_physical_indices": list(target),
                         "numerator_gaussian": list(value),
                         "denominator": 130 * 192 * 192,
                         "expected_b_coordinate": b_coordinate(target),
                         **stats})
    if [item["expected_b_coordinate"] for item in computed] != [48, -48, -48, 48]:
        raise AssertionError("scalar comparison coordinates drift")
    if [item["numerator_gaussian"] for item in computed] != [
            [2846638080, 0], [-2846638080, 0], [-2846638080, 0], [2846638080, 0]]:
        raise AssertionError(f"transverse scalar leading coordinates drift: {[(x['target_physical_indices'], x['numerator_gaussian']) for x in computed]}")
    if 2846638080 != 130 * 192 * 192 * 48 * 99 // 8:
        raise AssertionError("scalar proportionality")
    # A whole-column sign mutation changes the scalar answer.  This is a
    # genuine source alteration rather than a metadata-only control.
    original_column = source[0]
    source[0] = [[t, a, b, -re, -im] for t, a, b, re, im in original_column]
    mutated, _ = coordinate(targets[0])
    source[0] = original_column
    if mutated == tuple(computed[0]["numerator_gaussian"]):
        raise AssertionError("source sign mutation undetected")
    report = {
        "schema": "direct-splitting-grade14-transverse-leading-scalar-charge-dual-v1",
        "passed": True,
        "inputs_sha256": {"source": SOURCE_SHA, "screen": SCREEN_SHA,
                           "weyl": WEYL_SHA, "fock_join": JOIN_SHA,
                           "scalar14_tensors": QN_SHA, "scalar_image": IMAGE_SHA,
                           "exterior8_series": SERIES_SHA, "gamma": GAMMA_SHA,
                           "weyl_reduction_source": WEYL_CODE_SHA},
        "operator": "Y=sum_{i=0}^8 L_Hi(0) X_i in the H orthonormal screen",
        "radical_rule": "Take exterior degree3 of r_gamma times X_i degree2, then quantize W3 at s=1; no N1 contamination",
        "coordinates": computed,
        "charge_dual_label_transport": "T=C(Gamma_v1+Gamma_w1) applied to source N2 and original exterior8 L symbols before Weyl reduction; T preserves both B_v1 and B_w1",
        "leading_scalar_ratio_to_b": "99/8",
        "source_column_sign_mutation_detected": True,
        "mutated_first_numerator_gaussian": list(mutated),
        "boundary": "Four literal mixed-variance three-factor coordinates of a Spin9-singlet N3 source. A nonzero scalar leading term is certified given the separately checked source and L equivariance. No full constrained image, 16/9 low-type, or irreducibility conclusion.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "coordinates": computed,
                      "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
