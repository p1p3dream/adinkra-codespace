#!/usr/bin/env python3
"""One-coefficient source mutations for seven grade16 GPU canaries."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade16-regular-manifest.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    manifest = json.loads(MANIFEST.read_text())
    outputs = []
    for entry in manifest["available_geometric_columns"]:
        original = ROOT / entry["payload"]
        blob = bytearray(original.read_bytes())
        assert blob[:8] == b"P06PSGH1" and sha(original) == entry["payload_sha256"]
        mask, value = struct.unpack_from("<Iq", blob, 12)
        struct.pack_into("<q", blob, 16, value + 1)
        mutated = original.with_name(original.stem + "-mutant.bin")
        mutated.write_bytes(blob)
        assert mutated.read_bytes()[:16] == original.read_bytes()[:16]
        assert mutated.read_bytes()[24:] == original.read_bytes()[24:]
        outputs.append({"name": entry["name"], "formal_grade": entry["formal_degree"],
                        "source_mask": mask, "original_coefficient": value,
                        "mutant_coefficient": value + 1,
                        "mutant_path": str(mutated.relative_to(ROOT)),
                        "mutant_sha256": sha(mutated)})
    report = BASE / "actual-image-curvature-fourform-grade16-geometric-mutants.json"
    report.write_text(json.dumps({"schema": "p06-grade16-geometric-mutants-v1",
                                  "passed": True, "manifest_sha256": sha(MANIFEST),
                                  "mutations": outputs,
                                  "scope": "Each payload changes exactly one first coefficient by +1; output sensitivity remains to be checked."},
                                 indent=2, sort_keys=True) + "\n")
    print(sha(report))


if __name__ == "__main__":
    main()
