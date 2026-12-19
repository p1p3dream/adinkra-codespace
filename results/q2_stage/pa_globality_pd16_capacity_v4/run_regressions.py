"""Compare streamed sketch output with validated resident-sketch fixtures."""
import csv
import hashlib
import json
from pathlib import Path
import struct
import subprocess
import time

base = Path('results/q2_stage/pa_globality_pd16_projectors_v1')
reference = Path('results/q2_stage/pa_globality_pd16_capacity_v3')
output = Path('results/q2_stage/pa_globality_pd16_capacity_v4')
header = struct.Struct('<8s19I5Q8s8s32s')
jobs = list(csv.DictReader((base / 'jobs_full_v1.tsv').open(), delimiter='\t'))
receipts = []
for ordinal in (1, 2, 36):
    job = jobs[ordinal]
    destination = output / f'regression_{ordinal}.bin'
    started = time.monotonic()
    with (output / f'regression_{ordinal}.log').open('w') as log:
        subprocess.run([str(output / 'pa_globality_projector')] +
                       [job[k] for k in ('source', 'target', 'source_copies', 'copy',
                                        'nullity', 'fixture', 'width')] + [str(destination)],
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    old = (reference / f'shard2_regression_{ordinal}.bin').read_bytes()
    new = destination.read_bytes()
    a, b = (header.unpack(x[:header.size]) for x in (old, new))
    passed = a[:20] == b[:20] and a[25:] == b[25:] and old[header.size:] == new[header.size:]
    receipt = dict(ordinal=ordinal, domain=b[8], nullity=b[10], passed=passed,
                   seconds=time.monotonic() - started,
                   payload_sha256=hashlib.sha256(new[header.size:]).hexdigest())
    receipts.append(receipt)
    (output / 'regressions.json').write_text(json.dumps(receipts, indent=2) + '\n')
    print(json.dumps(receipt), flush=True)
    if not passed:
        raise RuntimeError('streamed/resident mathematical output mismatch')
