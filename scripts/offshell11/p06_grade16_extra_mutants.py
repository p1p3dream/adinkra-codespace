#!/usr/bin/env python3
"""One-coefficient mutation canaries for the six nongeometric grade16 columns."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade16-extra-mutants.json"
NAMES = [
    ("q1-theta18-00100-copy1", 14, "longitudinal"),
    ("q3-theta22-20100-copy1", 10, "longitudinal"),
    ("q3-theta22-20100-copy3", 10, "longitudinal"),
    ("aux-20010-theta24-copy1", 8, "cyclic-gpu"),
    ("aux-20010-theta24-copy2", 8, "cyclic-gpu"),
    ("aux-20100-theta26-copy1", 6, "cyclic-gpu"),
]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    entries=[]
    for name, degree, suffix in NAMES:
        original = BASE/f"actual-image-curvature-fourform-grade16-{name}-{suffix}.bin"
        blob=bytearray(original.read_bytes())
        assert blob[:8]==b"P06PSGH1"
        count=struct.unpack_from("<I",blob,8)[0]
        assert count and len(blob)==12+12*count
        mask,value=struct.unpack_from("<Iq",blob,12)
        assert mask.bit_count()==degree and value
        struct.pack_into("<q",blob,16,value+1)
        mutated=original.with_name(original.stem+"-mutant.bin")
        mutated.write_bytes(blob)
        assert mutated.read_bytes()[:16]==original.read_bytes()[:16]
        assert mutated.read_bytes()[24:]==original.read_bytes()[24:]
        entries.append({"name":name,"formal_degree":degree,"original":str(original.relative_to(ROOT)),
                        "original_sha256":sha(original),"mutant":str(mutated.relative_to(ROOT)),
                        "mutant_sha256":sha(mutated),"first_mask":mask,
                        "old_value":value,"new_value":value+1})
    report={"schema":"p06-grade16-extra-six-mutants-v1","passed":True,
            "entries":entries,
            "scope":"Exactly one first source coefficient changes by +1 in each of the six extra grade16 payloads; GPU sensitivity is checked separately."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":main()
