#!/usr/bin/env python3
"""Independent forward-H all17 actual h14 split jets and common image line."""

import hashlib
import json
import struct
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

from p06_grade16_aux_hook_independent_audit import parse, reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = BASE / "actual-image-curvature-fourform-grade10-h14-actual-source-jets-on-h12-kernel-v1.json"
COMMON = BASE / "actual-image-curvature-fourform-grade10-h12-h14-common-jet-kernel-image-v1.json"
MANIFEST = BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
H12 = BASE / "actual-image-curvature-fourform-grade10-h12-row0-2-necessary-binder-v1.json"
HEIGHTS = BASE / "actual-image-curvature-fourform-grade10-h12-formal-source-cache-v1.json"
IMAGE = BASE / "actual-image-curvature-fourform-grade10-full38-stream-rank.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade10-h14-all17-actual-jets-independent-v2.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def canonical(radical, active):
    inversions = sum(((active >> i) & 1) * (radical >> (i+1)).bit_count()
                     for i in range(16))
    return -1 if inversions & 1 else 1


def source_split(formal, local, n):
    grouped = defaultdict(dict)
    for mask, coefficient in formal.items():
        radical, active = mask & 65535, mask >> 16
        occupied, doubled = radical | active, radical & active
        singles = [i for i in range(16) if (occupied ^ doubled) >> i & 1]
        packed = sum(((active >> i) & 1) << j for j, i in enumerate(singles))
        key = occupied, doubled
        assert packed not in grouped[key]
        grouped[key][packed] = canonical(radical, active) * coefficient
    split = {}
    for (occupied, doubled), entries in grouped.items():
        singles = [i for i in range(16) if (occupied ^ doubled) >> i & 1]
        vector = [entries.get(i, 0) for i in range(1 << len(singles))]
        for j, spinor in enumerate(singles):
            a, b, c, d = local[spinor]
            bit = 1 << j
            for base in range(len(vector)):
                if base & bit:
                    continue
                x, y = vector[base], vector[base | bit]
                vector[base], vector[base | bit] = a*x+b*y, c*x+d*y
        factor = 1 << doubled.bit_count()
        for packed, value in enumerate(vector):
            if not value or doubled.bit_count()+len(singles)-packed.bit_count() != n:
                continue
            radical = active = doubled
            for j, spinor in enumerate(singles):
                if packed >> j & 1:
                    active |= 1 << spinor
                else:
                    radical |= 1 << spinor
            mask = radical | (active << 16)
            value *= factor * canonical(radical, active)
            assert value % 2 == 0 and mask not in split
            split[mask] = value//2
    return split


def payload_hash(records):
    digest = hashlib.sha256()
    for mask, coefficient in sorted(records.items()):
        digest.update(struct.pack("<Iq", mask, coefficient))
    return digest.hexdigest()


def rank(rows):
    pivots = {}
    for row in rows:
        row = [Q(x) for x in row]
        for p, old in sorted(pivots.items()):
            if row[p]:
                factor = row[p]
                row = [x-factor*y for x,y in zip(row,old)]
        p = next((i for i,x in enumerate(row) if x),None)
        if p is not None:
            factor = row[p]
            pivots[p] = [x/factor for x in row]
    return len(pivots)


def dot(a,b):
    return sum(Q(x)*Q(y) for x,y in zip(a,b))


def main():
    assert not OUT.exists()
    p,common,manifest,h12,heights,image = [json.loads(path.read_text()) for path in
                                         (PRODUCER,COMMON,MANIFEST,H12,HEIGHTS,IMAGE)]
    assert all(x["passed"] for x in (p,common,manifest,h12,heights,image))
    blob = GAMMA.read_bytes()
    assert blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(blob,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    h = np.eye(32,dtype=np.int64) + gamma[0]@(gamma[1]+gamma[6])
    local = [(int(h[i,i]),int(h[16+i,i]),int(h[i,16+i]),int(h[16+i,16+i])) for i in range(16)]
    assert all(a*d-b*c==2 for a,b,c,d in local)
    jets = {}
    for expected in p["active_h14_sources"]:
        index,n = expected["source_index"],expected["radical_degree"]
        item = manifest["ordered_columns"][index]
        path = ROOT/item["payload"]
        assert sha(path)==item["payload_sha256"]
        theta = item["theta_degree"]
        positive = reconstruct(parse(path,b"P06PSGH1"),theta,-1)
        for root in (2,1,0):
            positive = source_step(positive,root,False)
        formal = formal_from_theta(positive,theta)
        split = source_split(formal,local,n)
        assert len(formal)==expected["formal_support"]
        assert len(split)==expected["filtered_split_support"]
        assert payload_hash(split)==expected["split_sha256"]
        assert (list(min(split.items())) if split else None)==expected["first_cell"]
        jets[index]=split
        print(index,n,len(split),flush=True)
    indices=[x["index"] for x in heights["entries"]]
    results={}
    zero_indices=[i for i,j in jets.items() if not j]
    assert zero_indices==[0,8,9,24,33,36]
    for branch in ("plus","minus"):
        basis=[[Q(x) for x in row] for row in h12["branches"][branch]["remaining_source_basis"]]
        assert len(basis)==rank(basis)==14
        coordinate=[[row[i] for row in basis] for i in indices]
        assert rank(coordinate)==9
        jet_rows=[]
        for witness in p["branches"][branch]["h14_split_witness_rows"]:
            n,mask=witness["radical_degree"],witness["mask"]
            raw=[jets[item["source_index"]].get(mask,0) if item["radical_degree"]==n else 0
                 for item in p["active_h14_sources"]]
            source_row=[0]*38
            for item,value in zip(p["active_h14_sources"],raw):
                source_row[item["source_index"]]=value
            jet_rows.append([dot(source_row,row) for row in basis])
        assert rank(coordinate+jet_rows)==13
        line=common["branches"][branch]["primitive_full38_source_line"]
        assert rank(basis+[line])==14
        assert all(line[i]==0 for i in indices)
        assert [i for i,x in enumerate(line) if x]==zero_indices
        image_values=[dot(w["row"],line) for w in image["branches"][branch]["image_witnesses"]]
        assert image_values==common["branches"][branch]["nonnull_fhat_witness_values"]
        assert any(image_values)
        results[branch]={"h12_coordinate_rank":9,"h14_split_rank_on_h12_kernel":4,
                         "common_jet_kernel_dimension":1,
                         "common_line_nonzero_indices":zero_indices,
                         "nonnull_fhat_witness_values":[str(x) for x in image_values]}
    report={"schema":"p06-grade10-h14-all17-actual-jets-independent-v2",
            "passed":True,"active_h14_split_supports":{
                str(i):len(jet) for i,jet in jets.items()},"branches":results,
            "bindings":{str(path.relative_to(ROOT)):sha(path) for path in
                        (PRODUCER,COMMON,MANIFEST,H12,HEIGHTS,IMAGE,GAMMA)},
            "scope":"Independent all17 actual forward-H filtered h14 source jets with all sorted-payload hashes, four exact split-cell rank witnesses on the h12-coordinate kernel, and an explicit common one-dimensional source line with nonzero normalized-nonnull Fhat image. Source-only statement; full target, ambient h13 correction, earlier unselected h10 rows and later heights remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(OUT.relative_to(ROOT),sha(OUT))


if __name__=="__main__":main()
