#!/usr/bin/env python3
"""Inventory original probe section metadata without inferring compiler provenance."""
import hashlib
import json
import struct
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BINDINGS_PATH = ROOT / 'docs/11d-offshell-work/P00/runner-bindings-v2.json'
bindings = json.loads(BINDINGS_PATH.read_text())
assert bindings['binding_passed']
records = []
for name, family in sorted(bindings['families'].items()):
    probes = [entry for entry in family['sources'] if entry['path'].endswith('/probe')]
    assert len(probes) == 1 and probes[0]['matched']
    probe = probes[0]
    data = (ROOT / probe['path']).read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    assert digest == probe['expected'] == probe['actual']
    assert data[:6] == b'\x7fELF\x02\x01'  # ELF64 little-endian.
    section_offset = struct.unpack_from('<Q', data, 40)[0]
    entry_size, count, name_table_index = struct.unpack_from('<HHH', data, 58)
    assert entry_size == 64 and 0 < count < 2048 and name_table_index < count
    assert section_offset + entry_size * count <= len(data)
    sections = [struct.unpack_from('<IIQQQQIIQQ', data, section_offset + 64 * index)
                for index in range(count)]
    names = sections[name_table_index]
    name_bytes = data[names[4]:names[4] + names[5]]

    def section_name(item):
        start = item[0]
        assert start < len(name_bytes)
        end = name_bytes.index(b'\0', start)
        return name_bytes[start:end].decode('ascii')

    by_name = {section_name(item): item for item in sections}
    assert '.symtab' in by_name and '.comment' in by_name
    comment = by_name['.comment']
    raw_comment = data[comment[4]:comment[4] + comment[5]]
    labels = sorted(set(text.decode('ascii') for text in raw_comment.split(b'\0') if text))
    assert any('GCC: (Ubuntu 13.3.0' in label for label in labels)
    assert any('GCC: (GNU) 6.3.1' in label for label in labels)
    dwarf_sections = sorted(key for key in by_name if key.startswith(('.debug_', '.zdebug_')))
    assert not dwarf_sections
    records.append({'family': name, 'probe_path': probe['path'], 'probe_sha256': digest,
                    'section_count': count, 'symbol_table_present': True,
                    'dwarf_sections': dwarf_sections, 'comment_strings': labels})

assert len(records) == 5
print(json.dumps({
    'schema': 'offshell11-producer-elf-sections-v1',
    'runner_bindings_sha256': hashlib.sha256(BINDINGS_PATH.read_bytes()).hexdigest(),
    'producer_probes_checked': len(records),
    'families': records,
    'scope': 'original ELF section inventory only; linked .comment strings do not identify the exact host compiler for a source unit, and absent DWARF leaves original struct offsets unavailable',
}, indent=2, sort_keys=True))
