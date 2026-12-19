"""Detect monomial double rotations in the literal transverse spin frame."""
import json
from hashlib import sha256
from itertools import combinations
import numpy as np
import p05_full32_nonminimal_metric_n32_preflight as frame

def main():
    folder = "h_spinor_1760_physical_join_v1"
    filename = "device_report.json.basis.bin"
    source = f"{folder}/{filename}"
    digest = sha256((frame.A.R/source).read_bytes()).hexdigest()
    assert digest == frame.A.BINDS[source]
    G = frame.A.load(folder, 16392, (11,32,32), "i1", b"H1760MJ1", filename).astype(int)
    I = np.eye(32, dtype=int)
    generators = []
    examples = []
    planes = list(combinations(range(2,11), 2))
    for (i,j),(k,l) in combinations(planes, 2):
        if len({i,j,k,l}) != 4:
            continue
        twice = (I+G[i]@G[j])@(I+G[k]@G[l])
        if not np.all(np.sum(abs(twice),axis=1)==2) or np.max(abs(twice)) != 2:
            continue
        assert not (twice % 2).any()
        U = twice//2
        assert np.array_equal(U@U.T,I)
        assert all(np.array_equal(U@G[a],G[a]@U) for a in (0,1))
        # Each of the nine transverse directions maps to a signed direction.
        for a in range(2,11):
            img = U@G[a]@U.T
            assert sum(np.array_equal(img,sgn*M) for M in G[2:] for sgn in (-1,1)) == 1
        perm = np.argmax(abs(U),axis=1)
        assert np.all((perm < 16) == (np.arange(32) < 16))
        generators.append(tuple(map(int,perm[:16])))
        examples.append([i,j,k,l])
    group = {tuple(range(16))}
    todo = list(group)
    while todo:
        x = todo.pop()
        for g in generators:
            z = tuple(g[j] for j in x)
            if z not in group:
                todo.append(z)
                group.add(z)
    assert (len(examples),len(group)) == (42,10752)
    print(json.dumps({"frame_sha256":digest,"monomial_plane_pairs":examples,
        "unsigned_permutation_image_order_on_first_half":len(group),
        "scope":"Subgroup discovery only; no signed quotient cost or N33 residue."},indent=2))

if __name__ == "__main__":
    main()
