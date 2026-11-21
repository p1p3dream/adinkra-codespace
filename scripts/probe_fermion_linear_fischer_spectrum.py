#!/usr/bin/env python3
"""GPU exploratory spectrum, not an exact certificate."""
from pathlib import Path
import json
import sys
import torch
root = Path(__file__).resolve().parents[1]
data = bytearray((root / 'results/fermion_finite_gauge_resolution_v1/device_report.json.bin').read_bytes())
assert data[:8] == b'FERMRES1'
# Host only transfers the immutable serialized inputs. All matrix arithmetic is CUDA.
def get(dtype, offset, count):
    return torch.frombuffer(data, dtype=dtype, offset=offset, count=count).to('cuda')
four = '--four' in sys.argv
rows = 330 if four else 165
lower = 165 if four else 55
n = rows * 11
pairs = get(torch.int32, 531516 if four else 531296, lower).long()
triples = get(torch.int32, 532176 if four else 531516, rows).long()
p = (165 * torch.eye(165, dtype=torch.long, device='cuda') - 1) if four else get(torch.int16, 533496, 55 * 55).long().reshape(55, 55)
a = get(torch.int64, 757346 if four else 539546, rows * rows).reshape(rows, rows)
idx = torch.full((2048,), -1, dtype=torch.long, device='cuda')
idx[pairs] = torch.arange(lower, device='cuda')
t = torch.arange(n, device='cuda')
forms, axes = triples[t // 11], t % 11
row, col = forms[:, None], forms[None, :]
ra, ca = axes[:, None], axes[None, :]
active = ((row & (1 << ca)) != 0) & ((col & (1 << ra)) != 0)
left = idx[row ^ (1 << ca)].clamp_min(0)
right = idx[col ^ (1 << ra)].clamp_min(0)
k = a[(t // 11)[:, None], (t // 11)[None, :]] * (ra == ca)
k += active * (2 * (ra == ca).long() - 1) * p[left, right]
assert torch.equal(k, k.T)
eigen = torch.linalg.eigvalsh(k.to(torch.float64))
rounded = torch.round(eigen)
values, counts = torch.unique(rounded, return_counts=True)
print(json.dumps({'exploratory_only': True, 'matrix_dimension': n,
                  'maximum_distance_to_integer': torch.max(torch.abs(eigen-rounded)).item(),
                  'rounded_spectrum': list(zip(values.tolist(), counts.tolist()))}), flush=True)
out = root / ('results/fermion_quartic_linear_fischer_probe_v1' if four else 'results/fermion_linear_fischer_probe_v1')
out.mkdir(exist_ok=True)
# Serialization only. This matrix will require a separate exact certificate.
(out / 'k90.bin').write_bytes(k.cpu().contiguous().numpy().tobytes())
