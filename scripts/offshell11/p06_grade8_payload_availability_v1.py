#!/usr/bin/env python3
"""Read-only exact availability census for grade-eight longitudinal channels."""

import hashlib
import json
import math
import struct
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
ARCHIVE = ROOT / "data/eleven_dimensional_spinor_bridge"
INVENTORY = P06 / "actual-image-curvature-fourform-grade8-regular-hom-inventory-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade8-payload-availability-v1.json"
PREFIX = "actual-image-curvature-fourform-"

# A matching cyclic spinor is only an availability candidate.  The physical
# field Clebsch, s dressing, and common-parameter normalization are separate.
SOURCES = {
    (14, "00100", 1): "grade12-q1-theta14-00100-copy1-longitudinal.bin",
    (14, "00100", 2): "grade12-q1-theta14-00100-copy2-longitudinal.bin",
    (16, "00010", 1): "grade12-q2-theta16-00010-copy1-longitudinal.bin",
    (16, "00010", 2): "grade12-q2-theta16-00010-copy2-longitudinal.bin",
    (16, "10100", 1): "grade12-q2-theta16-10100-longitudinal.bin",
    (18, "10010", 1): "grade12-q3-theta18-10010-longitudinal.bin",
    (18, "20100", 1): "grade12-q3-theta18-20100-copy1-longitudinal.bin",
    (18, "20100", 2): "grade12-q3-theta18-20100-copy2-longitudinal.bin",
    (18, "20100", 3): "grade12-q3-theta18-20100-copy3-longitudinal.bin",
    (18, "00100", 1): "grade16-q1-theta18-00100-copy1-longitudinal.bin",
    (18, "00100", 2): "grade16-q1-theta18-00100-copy2-longitudinal.bin",
    (20, "20010", 1): "grade12-q4-theta20-20010-copy1-longitudinal.bin",
    (20, "20010", 2): "grade12-q4-theta20-20010-copy2-longitudinal.bin",
    (20, "20010", 3): "grade12-q4-theta20-20010-copy3-longitudinal.bin",
    (20, "30100", 1): "grade12-q4-theta20-30100-aux-longitudinal.bin",
    (20, "00010", 1): "grade16-q2-theta20-00010-longitudinal.bin",
    (22, "30010", 1): "grade12-q5-theta22-30010-copy1-longitudinal.bin",
    (22, "30010", 2): "grade12-q5-theta22-30010-copy2-longitudinal.bin",
    (22, "40100", 1): "grade12-q5-theta22-40100-aux-longitudinal.bin",
    (22, "20100", 1): "grade16-q3-theta22-20100-copy1-longitudinal.bin",
    (22, "20100", 2): "grade16-q3-theta22-20100-copy3-longitudinal.bin",
    (22, "00100", 1): "grade20-q1-theta22-longitudinal.bin",
    (24, "20010", 1): "grade16-aux-20010-theta24-longitudinal-copy1.bin",
    (24, "20010", 2): "grade16-aux-20010-theta24-longitudinal-copy2.bin",
    (24, "00010", 1): "grade12-q6-theta24-00010-longitudinal.bin",
    (26, "20100", 1): "grade16-aux-20100-theta26-longitudinal-copy1.bin",
    (26, "00100", 1): "grade24-longitudinal-q1-theta26.bin",
    (28, "00010", 1): "grade24-longitudinal-q2-theta28-00010.bin",
    (30, "00100", 1): "grade28-q1-theta30-longitudinal.bin",
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    inv = json.loads(INVENTORY.read_text())
    assert inv["passed"] and inv["complete_strict_regular_source_dimension"] == 47
    entries = []
    totals = defaultdict(lambda: {"channels": 0, "cyclic_bytes": 0,
                                "cyclic_terms": 0, "positive_conversion_bytes": 0,
                                "positive_conversion_terms": 0,
                                "primitive_missing": 0})
    dressed_keys = set()
    for row in inv["complete_irrep_rows"]:
        theta, label, q, s = (row[k] for k in ("theta", "irrep", "momentum_degree", "s_power"))
        for copy in range(1, row["hom_multiplicity"] + 1):
            item = {"theta": theta, "formal_degree": 32 - theta, "irrep": label,
                    "q": q, "primitive_q": row["primitive_momentum_degree"],
                    "s_power": s, "copy": copy}
            stats = totals[str(q)]
            stats["channels"] += 1
            if s:
                key = (theta, label, copy)
                assert key in SOURCES
                dressed_keys.add(key)
                path = P06 / (PREFIX + SOURCES[key])
                assert path.exists(), path
                blob = path.read_bytes()
                magic = blob[:8]
                assert magic in (b"P06PSGH1", b"P06G16L1")
                n = struct.unpack_from("<I", blob, 8)[0]
                assert n > 0 and len(blob) == 12 + 12*n
                degree = 32-theta if magic == b"P06PSGH1" else theta
                prior_mask = -1
                max_abs = 0
                absolute_sum = 0
                for offset in range(12, len(blob), 12):
                    mask, coefficient = struct.unpack_from("<Iq", blob, offset)
                    assert mask.bit_count() == degree and mask > prior_mask and coefficient
                    prior_mask = mask
                    max_abs = max(max_abs, abs(coefficient))
                    absolute_sum += abs(coefficient)
                item.update({"status": "cyclic_candidate" if magic == b"P06PSGH1"
                             else "positive_requires_cyclic_conversion",
                             "payload": str(path.relative_to(ROOT)),
                             "payload_sha256": hashlib.sha256(blob).hexdigest(),
                             "payload_magic": magic.decode(), "payload_terms": n,
                             "payload_bytes": len(blob), "payload_max_abs": max_abs,
                             "payload_absolute_sum": absolute_sum})
                if magic == b"P06PSGH1":
                    stats["cyclic_bytes"] += len(blob)
                    stats["cyclic_terms"] += n
                else:
                    stats["positive_conversion_bytes"] += len(blob)
                    stats["positive_conversion_terms"] += n
            else:
                archive = ARCHIVE / f"level{theta}_{label}_highest_weight_kernel"
                files = sorted(ARCHIVE.glob(archive.name + "*"))
                archive_path = files[copy-1] if len(files) >= copy else None
                item.update({"status": "primitive_longitudinal_missing",
                             "highest_archive": str(archive_path.relative_to(ROOT)) if archive_path else None,
                             "highest_archive_sha256": sha(archive_path) if archive_path else None,
                             "highest_archive_bytes": archive_path.stat().st_size if archive_path else None,
                             "full_exterior_worst_case_terms": math.comb(32, 32-theta),
                             "full_exterior_worst_case_bytes": 12 + 12*math.comb(32, 32-theta)})
                stats["primitive_missing"] += 1
            entries.append(item)
    assert len(entries) == 47 and len(dressed_keys) == len(SOURCES) == 29
    assert sum(e["status"] == "cyclic_candidate" for e in entries) == 26
    assert sum(e["status"] == "positive_requires_cyclic_conversion" for e in entries) == 3
    assert sum(e["status"] == "primitive_longitudinal_missing" for e in entries) == 18
    assert sum(e["highest_archive"] is not None for e in entries if not e["s_power"]) == 5
    assert sum(e["highest_archive"] is None for e in entries if not e["s_power"]) == 13
    report = {"schema": "p06-grade8-payload-availability-v1", "passed": True,
              "complete_abstract_channels": 47,
              "dressed_cyclic_candidate_present": 26,
              "dressed_positive_conversion_required": 3,
              "new_primitive_longitudinal_missing": 18,
              "new_primitive_highest_archive_present": 5,
              "new_primitive_highest_archive_missing": 13,
              "entries": entries, "per_q": dict(totals),
              "known_candidate_total_bytes": sum(e.get("payload_bytes", 0) for e in entries),
              "known_candidate_total_terms": sum(e.get("payload_terms", 0) for e in entries),
              "input_sha256": {str(INVENTORY.relative_to(ROOT)): sha(INVENTORY)},
              "scope": "Read-only longitudinal spinor payload availability, not complete grade-eight source readiness. Every s-dressed source reuses a matching higher-grade spinor state only at s=1; field Clebsch, copy independence, physical normalization and cyclic conversion for three positive ABI files remain unbound. All 18 new primitive longitudinal states are absent. The full-exterior size is a loose hard cap, not a disk forecast. No i64, VRAM, GPU join, C/Fhat rank, or selector claim."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), report["known_candidate_total_bytes"], report["known_candidate_total_terms"])


if __name__ == "__main__":
    main()
