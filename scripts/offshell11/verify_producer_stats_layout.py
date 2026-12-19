#!/usr/bin/env python3
"""Cross-compile source Stats declarations against the pinned x86-64 layout."""
import hashlib
import json
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
layout_path = ROOT / 'docs/11d-offshell-work/P00/legacy-layouts.json'
binding_path = ROOT / 'docs/11d-offshell-work/P00/runner-bindings-v2.json'
layouts = json.loads(layout_path.read_text())['formats']
bindings = json.loads(binding_path.read_text())['families']
records = []
for magic, layout in sorted(layouts.items()):
    if not layout.get('stats_bytes'):
        continue
    source_path = layout['source_file']
    source = (ROOT / source_path).read_bytes()
    source_hash = hashlib.sha256(source).hexdigest()
    matching_bindings = [entry for family in bindings.values() for entry in family['sources']
                         if entry['path'] == source_path and entry['matched']
                         and entry['expected'] == source_hash]
    assert matching_bindings, source_path
    text = source.decode()
    assert '#pragma pack' not in text and '__attribute__((packed))' not in text
    declarations = re.findall(r'struct Stats\s*\{[^{}]*\};', text)
    assert declarations, source_path
    declaration = declarations[-1]
    checks = ['static_assert(sizeof(unsigned)==4);', 'static_assert(sizeof(int)==4);',
              'static_assert(sizeof(unsigned long long)==8);',
              'static_assert(alignof(unsigned long long)==8);',
              f'static_assert(sizeof(Stats)=={layout["stats_bytes"]});']
    for name, field in sorted(layout['stats_fields'].items()):
        checks.append(f'static_assert(__builtin_offsetof(Stats,{name})=={field["offset"]});')
    unit = declaration + '\n' + '\n'.join(checks) + '\n'
    result = subprocess.run(['clang++', '-target', 'x86_64-unknown-linux-gnu',
                             '-std=c++17', '-x', 'c++', '-fsyntax-only', '-'],
                            input=unit, text=True, capture_output=True, check=False)
    assert result.returncode == 0, (magic, result.stderr)
    records.append({'magic': magic, 'source_file': source_path, 'source_sha256': source_hash,
                    'stats_declarations_in_source': len(declarations),
                    'selected_declaration': 'last Stats declaration',
                    'stats_bytes': layout['stats_bytes'],
                    'field_offsets_checked': len(layout['stats_fields'])})

print(json.dumps({
    'schema': 'offshell11-producer-stats-layout-v1',
    'target': 'x86_64-unknown-linux-gnu, C++17, no packing attribute or pragma in selected files',
    'compiler_role': 'independent cross-target layout check, not the historical producer compiler',
    'layouts_checked': len(records),
    'total_field_offsets_checked': sum(x['field_offsets_checked'] for x in records),
    'records': records,
    'scope': 'source-declared Stats layout corroboration only; not a portable coefficient export, compiler identity proof or full historical provenance',
}, indent=2, sort_keys=True))
