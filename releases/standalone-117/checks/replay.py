"""Check evidence hashes, compare generated Lean source, replay the portable verifiers."""
import hashlib
from pathlib import Path, PurePosixPath
import subprocess
import sys
import tarfile
import tempfile

root = Path(__file__).resolve().parents[1]
if not __debug__:
    raise RuntimeError("Do not use Python's -O mode to verify certificates.")
for entry in (root/'SHA256SUMS').read_text().splitlines():
    expected, name = entry.split('  ', 1)
    p = root / name
    if hashlib.sha256(p.read_bytes()).hexdigest() != expected:
        raise ValueError(f'checksum mismatch: {name}')
subprocess.run([sys.executable, '-I', str(root/'checks/generate_lean.py')], check=True)
for bundle, verifier in [('direct-frame', 'verify-leading.py'),
                         ('gauge-wave', 'verify-wave.py'),
                         ('pinned-certificate', 'verify117.py')]:
    with tempfile.TemporaryDirectory() as tmp, tarfile.open(root/f'evidence/{bundle}.tar.gz') as t:
        for f in t.getmembers():
            name = PurePosixPath(f.name)
            if name.is_absolute() or '..' in name.parts or not f.isfile():
                raise ValueError(f'unexpected member: {name}')
            target = Path(tmp)/str(name)
            target.parent.mkdir(exist_ok=True, parents=True)
            with target.open('xb') as dst:
                dst.write(t.extractfile(f).read())
        subprocess.run([sys.executable, '-I', str(Path(tmp)/verifier)], check=True)
print('PASS: release hashes, source regeneration and three literal certificate checks.')
