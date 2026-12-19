#!/usr/bin/env python3
"""Independent cyclic and exterior-rotor canaries for grade14 q3 h4 jets."""
import hashlib
import itertools
import json
import random
import struct
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

from p06_psi_gamma_traceless_highest import WEIGHTS, LOOKUP

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = P06 / "actual-image-curvature-fourform-grade14-q3-h4-filtered-jets.json"
SOURCE = P06 / "actual-image-curvature-fourform-grade14-q3-theta20-20100-copies.json"
OPTIONS = P06 / "actual-image-curvature-fourform-grade14-q3-h4-filtered-rotor-options.bin"
EXE = ROOT / "results/p06_grade14_filtered_rotor_n4"
OUT = P06 / "actual-image-curvature-fourform-grade14-q3-h4-filtered-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path, magic):
    raw = path.read_bytes()
    assert raw[:8] == magic
    n = struct.unpack_from("<I", raw, 8)[0]
    assert len(raw) == 12 + 12*n
    records = dict(struct.unpack_from("<Iq", raw, 12 + 12*i) for i in range(n))
    assert len(records) == n
    return records


def parity(items):
    return -1 if sum(a > b for i, a in enumerate(items) for b in items[i+1:]) % 2 else 1


def lower(state, root):
    moves = {}
    for old, weight in enumerate(WEIGHTS):
        nxt = list(weight)
        nxt[root] -= 2
        if root < 4:
            nxt[root+1] += 2
        if tuple(nxt) in LOOKUP:
            moves[old] = LOOKUP[tuple(nxt)]
    result = defaultdict(int)
    for mask, value in state.items():
        for old in moves:
            if not (mask >> old & 1):
                continue
            new = moves[old]
            if mask >> new & 1:
                continue
            a, b = sorted((old, new))
            between = (mask >> (a+1)) & ((1 << (b-a-1)) - 1)
            result[mask ^ (1 << old) ^ (1 << new)] += value * (-1 if between.bit_count() & 1 else 1)
    return {m: v for m, v in result.items() if v}


def wedge_forward(mask, value, options):
    old = [i for i in range(32) if mask >> i & 1]
    result = defaultdict(int)
    for bits in itertools.combinations(range(12), 4):
        radical = set(bits)
        chosen = [options[a][0 if k in radical else 1] for k, a in enumerate(old)]
        indices = [x[0] for x in chosen]
        if len(set(indices)) != 12:
            continue
        output = sum(1 << i for i in indices)
        result[output] += value * parity(indices) * __import__("math").prod(x[1] for x in chosen)
    return {m: c for m, c in result.items() if c}


def wedge_backward(target, formal, options):
    reverse = defaultdict(list)
    for old, pair in enumerate(options):
        for new, coeff in pair:
            reverse[new].append((old, coeff))
    output = [i for i in range(32) if target >> i & 1]
    assert len(output) == 12 and (target & 65535).bit_count() == 4
    choices = [reverse[i] for i in output]
    assert all(len(x) == 2 for x in choices)
    total = 0
    for combo in itertools.product(*choices):
        sources = [x[0] for x in combo]
        if len(set(sources)) != 12:
            continue
        srcmask = sum(1 << i for i in sources)
        source_coeff = formal.get(srcmask, 0)
        if not source_coeff:
            continue
        # Output labels are sorted. The same inversion parity gives the
        # determinant term for the ordered source generator word.
        total += source_coeff * parity(sources) * __import__("math").prod(x[1] for x in combo)
    return total


def main():
    receipt = json.loads(PRIMARY.read_text())
    assert receipt["passed"] and receipt["options_sha256"] == sha(OPTIONS)
    source = json.loads(SOURCE.read_text())
    assert receipt["source_receipt_sha256"] == sha(SOURCE) and source["passed"]
    ints = struct.unpack("<128i", OPTIONS.read_bytes())
    options = [[(ints[4*i], ints[4*i+1]), (ints[4*i+2], ints[4*i+3])]
               for i in range(32)]
    assert all(0 <= p[0][0] < 16 and 16 <= p[1][0] < 32 for p in options)
    assert all((v != 0) for pair in options for _, v in pair)
    summary = []
    for entry in receipt["entries"]:
        copy = entry["copy"]
        formal_path = P06 / f"actual-image-curvature-fourform-grade14-q3-20100-copy{copy}-common-formal.bin"
        raw_path = P06 / f"actual-image-curvature-fourform-grade14-q3-20100-copy{copy}-common-h4-rotor-numerator.bin"
        payload_path = ROOT / entry["payload"]
        assert sha(formal_path) == entry["formal_sha256"]
        assert sha(raw_path) == entry["rotor_numerator_sha256"]
        assert sha(payload_path) == entry["payload_sha256"]
        formal = load(formal_path, b"P06F14I1")
        source_entry = next(e for e in source["entries"] if e["archive_copy"] == copy)
        positive = load(ROOT / source_entry["positive_D5_payload"], b"P06G14L1")
        lowered = lower(lower(lower(positive, 2), 1), 0)
        # For theta=20/formal=12, the cyclic-top bridge phase reduces to
        # (-1)^(sum of occupied original generator labels).
        expected_formal = {}
        for mask, value in lowered.items():
            exponent = sum(i for i in range(32) if mask >> i & 1)
            expected_formal[mask ^ 0xffffffff] = value * (-1 if exponent & 1 else 1)
        assert formal == expected_formal
        numerator = load(raw_path, b"P06F14O1")
        payload = load(payload_path, b"P06H14J1")
        assert len(formal) == entry["formal_terms"]
        assert len(payload) == entry["split_h4_terms"]
        assert numerator == {m: 2*v for m, v in payload.items()}
        assert all(m.bit_count() == 12 for m in formal)
        assert all(m.bit_count() == 12 and (m & 65535).bit_count() == 4 for m in payload)
        # Cyclic top complement is an involution on masks, independently of
        # the phase convention. Check all masks, not only a sample.
        assert len({m ^ 0xffffffff for m in formal}) == len(formal)
        assert all((m ^ 0xffffffff).bit_count() == 20 for m in formal)
        rng = random.Random(140300 + copy)
        old_masks = sorted(formal)
        source_sample = old_masks[:16] + old_masks[-16:] + rng.sample(old_masks, 32)
        direct = defaultdict(int)
        for mask in source_sample:
            for target, value in wedge_forward(mask, formal[mask], options).items():
                direct[target] += value
        direct = {m: v for m, v in direct.items() if v}
        with tempfile.TemporaryDirectory() as tmp:
            inp = Path(tmp) / "in.bin"
            out = Path(tmp) / "out.bin"
            inp.write_bytes(b"P06F14I1" + struct.pack("<I", len(source_sample)) +
                            b"".join(struct.pack("<Iq", m, formal[m]) for m in sorted(source_sample)))
            subprocess.run([str(EXE), str(inp), str(OPTIONS), str(out)],
                           check=True, capture_output=True)
            assert load(out, b"P06F14O1") == direct
        output_masks = sorted(payload)
        targets = output_masks[:8] + output_masks[-8:] + rng.sample(output_masks, 24)
        for target in targets:
            assert wedge_backward(target, formal, options) == numerator[target]
        summary.append({"copy": copy, "formal_terms": len(formal),
                        "split_h4_terms": len(payload),
                        "independent_forward_input_masks": len(source_sample),
                        "independent_backward_output_masks": len(targets),
                        "complete_D5_lowering_and_cyclic_phase_masks": len(formal),
                        "height": entry["height"], "parameter_factor": "1/2"})
    output = {"schema": "p06-grade14-q3-h4-filtered-independent-audit-v1",
              "passed": True, "primary_sha256": sha(PRIMARY),
              "options_sha256": sha(OPTIONS), "entries": summary,
              "scope": "Independent exterior forward source canaries and backward full-payload coefficient canaries, complete ABI and cyclic mask-complement checks. Does not independently rederive the D5 lowering or scan every output coefficient."}
    OUT.write_text(json.dumps(output, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
