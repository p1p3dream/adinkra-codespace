#!/usr/bin/env python3
"""Read-only producer-binary architecture check for frozen component payloads."""
import hashlib
import json
import struct
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
bindings = json.loads((ROOT / 'docs/11d-offshell-work/P00/runner-bindings-v2.json').read_text())
assert bindings['binding_passed']
families = []
for name, family in sorted(bindings['families'].items()):
    probes = [entry for entry in family['sources'] if entry['path'].endswith('/probe')]
    assert len(probes) == 1 and probes[0]['matched']
    probe = probes[0]
    path = ROOT / probe['path']
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    assert digest == probe['expected'] == probe['actual']
    with path.open('rb') as stream:
        header = stream.read(64)
    assert header[:4] == b'\x7fELF'
    assert header[4] == 2  # ELFCLASS64
    assert header[5] == 1  # ELFDATA2LSB
    assert header[6] == 1  # EV_CURRENT
    elf_type, machine, version = struct.unpack_from('<HHI', header, 16)
    assert elf_type == 3 and machine == 62 and version == 1  # PIE, x86-64
    assert struct.unpack_from('<H', header, 52)[0] == 64  # ELF header size
    families.append({'family': name, 'probe_path': probe['path'], 'probe_sha256': digest,
                     'elf_class': 64, 'elf_endianness': 'little', 'elf_machine': 'x86-64',
                     'elf_type': 'PIE'})

print(json.dumps({
    'schema': 'offshell11-producer-elf-abi-v1',
    'runner_bindings_sha256': hashlib.sha256(
        (ROOT / 'docs/11d-offshell-work/P00/runner-bindings-v2.json').read_bytes()).hexdigest(),
    'producer_probes_checked': len(families),
    'families': families,
    'scope': 'binary architecture/endianness only; C++ struct offsets still rely on source declarations and observed payload headers, and historical execution provenance is not proved',
}, indent=2, sort_keys=True))
