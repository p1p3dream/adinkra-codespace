#!/usr/bin/env python3
"""Authenticate and install the two immutable canonical tail input banks."""

import argparse
import ctypes
from hashlib import sha256
import json
import os
from pathlib import Path
import re
from tempfile import TemporaryDirectory


def rename_no_replace(source, destination):
    """Publish an input directory atomically, without replacing another writer."""
    libc = ctypes.CDLL(None, use_errno=True)
    renameat2 = libc.renameat2  # Linux, where the canonical workers run.
    renameat2.argtypes = [ctypes.c_int, ctypes.c_char_p, ctypes.c_int, ctypes.c_char_p, ctypes.c_uint]
    renameat2.restype = ctypes.c_int
    if renameat2(-100, os.fsencode(source), -100, os.fsencode(destination), 1):
        code = ctypes.get_errno()
        raise OSError(code, os.strerror(code), str(destination))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source_root", type=Path)
    p.add_argument("destination_root", type=Path)
    p.add_argument("manifest", type=Path)
    a = p.parse_args()
    src, dst = a.source_root.resolve(strict=True), a.destination_root.resolve(strict=True)
    assert src != dst
    manifest_raw = a.manifest.read_bytes()
    files = {}
    folders = {"20001": {}, "30001": {}}
    for line in manifest_raw.decode("ascii").splitlines():
        digest, item = line.split("  ", 1)
        match = re.fullmatch(r"results/adynkra_11d_second_momentum_(20001|30001)_checkpoints/"
                             r"(abstract_(?:20001|30001)_from_[0-9]{5}\.json|"
                             r"embedded_(?:20001|30001)_from_[0-9]{5}_copy[0-9]+\.json)", item)
        assert match and re.fullmatch(r"[0-9a-f]{64}", digest) and item not in files
        tranche, name = match.groups()
        assert name.split("_")[1] == tranche
        f = src / item
        assert not f.is_symlink() and f.is_file()
        data = f.read_bytes()
        assert sha256(data).hexdigest() == digest
        json.loads(data)
        folders[tranche][name] = data
        files[item] = digest
    assert [len(folders[t]) for t in ("20001", "30001")] == [13, 23]
    assert [sum(n.startswith("embedded_") for n in folders[t]) for t in ("20001", "30001")] == [9, 15]
    results = dst / "results"
    assert not results.is_symlink()
    results.mkdir(exist_ok=True)
    leaves = {t: results / f"adynkra_11d_second_momentum_{t}_checkpoints" for t in folders}
    assert all(not os.path.lexists(d) for d in leaves.values())
    with TemporaryDirectory(prefix=".tail-banks-", dir=results) as root:
        for t, leaf in leaves.items():
            work = Path(root) / leaf.name
            work.mkdir()
            for name, raw in folders[t].items():
                tmp = work / name
                with tmp.open("xb") as out:
                    out.write(raw)
                    out.flush()
                    os.fsync(out.fileno())
        for leaf in leaves.values():
            assert not os.path.lexists(leaf)
            rename_no_replace(Path(root) / leaf.name, leaf)
    for item, digest in files.items():
        assert sha256((dst / item).read_bytes()).hexdigest() == digest
    print(json.dumps({"schema": "11d-canonical-tail-immutable-checkpoint-banks-v1",
                      "source": str(src), "destination": str(dst), "files": len(files),
                      "columns_covered": [53, 76],
                      "manifest_sha256": sha256(manifest_raw).hexdigest(),
                      "source_and_installed_bytes_match": True}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
