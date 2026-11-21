#!/usr/bin/env python3
"""Phase 0 (corrected stabilizer-orbit test): can the members of the nine
Garden-class taxonomy classes in census items 52 and 204 be materialized by
normalizer conjugation alone, with no search rerun?

Procedure per stored representative G of target class k in item i
(the corrected exact-point-stabilizer prescription):

  1. Enumerate the FULL m=3 normalizer N(A_L) (82,944 elements, cached by
     group_n.group_elements).
  2. For each N = D(perm, signs): G' = D G D^-1 (conj_matrix).  Retain N only
     if the leading 4x4 integer block of G' EQUALS the leading block of G
     (this is "N fixes the exact item prefix", tested directly per conjugate;
     it is never inferred from block structure, because block-moving elements
     make the leading block of G' depend on all of G).
  3. Recompute the taxonomy key of G' from scratch (nnz, ordered support mask,
     ordered 9-tuple of block ranks).  A block permutation can preserve nnz
     while moving support and rank positions, so preservation is NEVER
     assumed.  Keep G' only if the key equals the target key k.
  4. Dedup by matrix identity.  Global -I acts trivially by conjugation, so
     N and -N produce identical images and matrix-identity dedup performs the
     quotient automatically.
  5. Verify every kept matrix satisfies G'^2 = A_L exactly.
  6. Compare orbit cardinality AND splitmix64 checksum of hash_intmat against
     the shard's class record.  Equal count+checksum => the class is fully
     materialized by group action; smaller => partial coverage only.

Payoff step: Garden classification (all four conjugated colors integer signed
permutations) over every materialized matrix, answering how many of the class
population actually qualify.

Run: python3 scripts/lever_a/garden_class_orbit_coverage.py
"""
import glob
import json
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import group_n  # noqa: E402

SHARD_DIRS = [
    os.path.join(ROOT, "results", "cls_g_csp_shards_L_3blocks_canonical"),
    os.path.join(ROOT, "results", "cls_g_csp_shards_L_3blocks_canonical_stonkbot_mirror"),
    os.path.join(ROOT, "results", "cls_g_csp_shards_L_3blocks_canonical_b300_mirror"),
]
A_PATH = os.path.join(ROOT, "results", "four_color_cls_gmatrix.json")
OUT_DIR = os.path.join(ROOT, "results", "garden-class-stabilizer-orbit-coverage-20260828")

CLS_L = [
    [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12],
    [2, -1, 4, -3, 6, -5, -8, 7, -10, 9, 12, -11],
    [3, -4, -1, 2, -7, -8, 5, 6, 11, 12, -9, -10],
    [4, 3, -2, -1, -8, 7, -6, 5, -12, 11, -10, 9],
]
N = 12

# The nine Garden-class keys (bucket 1 in the 2026-08-22 scan), with the item
# whose shard first stored each representative.
TARGET_KEYS = {
    (52, (24, 161, (4, 0, 0, 0, 0, 4, 0, 4, 0))),
    (52, (24, 273, (4, 0, 0, 0, 4, 0, 0, 0, 4))),
    (52, (28, 161, (4, 0, 0, 0, 0, 4, 0, 4, 0))),
    (52, (32, 305, (4, 0, 0, 0, 4, 4, 0, 0, 4))),
    (52, (32, 433, (4, 0, 0, 0, 4, 4, 0, 4, 4))),
    (52, (40, 305, (4, 0, 0, 0, 4, 4, 0, 0, 4))),
    (52, (60, 433, (4, 0, 0, 0, 4, 4, 0, 4, 4))),
    (204, (24, 84, (0, 0, 4, 0, 4, 0, 4, 0, 0))),
    (204, (24, 266, (0, 4, 0, 4, 0, 0, 0, 0, 4))),
}

M64 = (1 << 64) - 1


def splitmix64(x):
    x = (x + 0x9E3779B97F4A7C15) & M64
    z = x
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
    return z ^ (z >> 31)


def hash_intmat(g):
    h = 0x243F6A8885A308D3
    for row in g:
        for v in row:
            h = splitmix64(h ^ (v & M64))
    return h


def det2(a, r, c):
    return a[r[0]][c[0]] * a[r[1]][c[1]] - a[r[0]][c[1]] * a[r[1]][c[0]]


def det3(a, r, c):
    return (a[r[0]][c[0]] * det2(a, (r[1], r[2]), (c[1], c[2]))
            - a[r[0]][c[1]] * det2(a, (r[1], r[2]), (c[0], c[2]))
            + a[r[0]][c[2]] * det2(a, (r[1], r[2]), (c[0], c[1])))


def det4(a):
    return (a[0][0] * det3(a, (1, 2, 3), (1, 2, 3))
            - a[0][1] * det3(a, (1, 2, 3), (0, 2, 3))
            + a[0][2] * det3(a, (1, 2, 3), (0, 1, 3))
            - a[0][3] * det3(a, (1, 2, 3), (0, 1, 2)))


def rank4(b):
    if det4(b) != 0:
        return 4
    from itertools import combinations
    for r in combinations(range(4), 3):
        for c in combinations(range(4), 3):
            if det3(b, r, c) != 0:
                return 3
    for r in combinations(range(4), 2):
        for c in combinations(range(4), 2):
            if det2(b, r, c) != 0:
                return 2
    return 1 if any(b[i][j] != 0 for i in range(4) for j in range(4)) else 0


def class_key(g):
    nnz = 0
    support = 0
    ranks = []
    for bi in range(3):
        for bj in range(3):
            b = [[g[4 * bi + u][4 * bj + w] for w in range(4)] for u in range(4)]
            r = rank4(b)
            ranks.append(r)
            if r > 0:
                support |= 1 << (bi * 3 + bj)
            nnz += sum(1 for row in b for x in row if x != 0)
    return (nnz, support, tuple(ranks))


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(N)) for j in range(N)]
            for i in range(N)]


def address_to_matrix(addr):
    M = [[Fraction(0)] * N for _ in range(N)]
    for i, a in enumerate(addr):
        M[i][abs(a) - 1] = Fraction(1 if a > 0 else -1)
    return M


def inverse(A):
    M = [list(map(Fraction, A[i])) + [Fraction(int(i == j)) for j in range(N)]
         for i in range(N)]
    for c in range(N):
        p = next(r for r in range(c, N) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        piv = M[c][c]
        M[c] = [x / piv for x in M[c]]
        for r in range(N):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [row[N:] for row in M]


def is_signed_perm(C):
    for row in C:
        nz = [x for x in row if x != 0]
        if len(nz) != 1 or abs(nz[0]) != 1:
            return False
    for j in range(N):
        nz = [C[i][j] for i in range(N) if C[i][j] != 0]
        if len(nz) != 1 or abs(nz[0]) != 1:
            return False
    return True


def is_integer(C):
    return all(x.denominator == 1 for row in C for x in row)


def garden_bucket(Gi):
    G = [list(map(Fraction, row)) for row in Gi]
    Ginv = inverse(G)
    bucket = 1
    for Laddr in CLS_L[1:]:  # color 1 is the identity; conjugation trivial
        Lc = address_to_matrix(Laddr)
        C = matmul(matmul(G, Lc), Ginv)
        if not is_integer(C):
            return 3
        if not is_signed_perm(C):
            bucket = 2
    return bucket


def main():
    checks = []

    def check(label, ok, info=""):
        checks.append(ok)
        print("[%s] %s%s" % ("PASS" if ok else "FAIL", label,
                             ("  (%s)" % info) if info else ""))

    # ---- records for the nine target classes ----
    records = {}  # (item, key) -> {count, checksum, rep}
    for d in SHARD_DIRS:
        for p in sorted(glob.glob(os.path.join(d, "shard_*.json"))):
            s = json.load(open(p))
            if s["item"] not in (52, 204):
                continue
            for c in s["classes"]:
                key = (c["nnz"], c["support"], tuple(c["ranks"]))
                if (s["item"], key) not in TARGET_KEYS:
                    continue
                cs = int(c["checksum"], 16)
                rec = records.setdefault((s["item"], key),
                                         {"count": c["count"], "checksum": cs,
                                          "rep": tuple(tuple(r) for r in c["rep"])})
                if rec["count"] != c["count"] or rec["checksum"] != cs:
                    print("MIRROR DISAGREEMENT", s["item"], key)
                    sys.exit(1)
    check("all nine (item, class) records found in shards", len(records) == 9,
          "%d" % len(records))

    A = json.load(open(A_PATH))["A_L"]

    # ---- normalizer ----
    elems = group_n.group_elements(3, "L")
    check("normalizer census has 82,944 elements", len(elems) == 82944,
          "%d" % len(elems))

    # -I acts trivially: conj by (identity, all -1) must equal identity conj.
    id_elem = (list(range(12)), [1] * 12)
    neg_elem = (list(range(12)), [-1] * 12)
    G0 = next(iter(records.values()))["rep"]
    conj_id = group_n.conj_matrix(G0, *id_elem)
    check("global -I conjugates trivially (N and -N give identical images)",
          group_n.conj_matrix(G0, *neg_elem) == conj_id)

    os.makedirs(OUT_DIR, exist_ok=True)
    summary = []
    all_mats = {}

    for (item, key) in sorted(records):
        rec = records[(item, key)]
        G = rec["rep"]
        prefix = tuple(tuple(r) for r in (row[:4] for row in G[:4]))
        target_count = rec["count"]

        # Sanity: the stored rep is itself a solution with the target key.
        check("item %d key %s stored rep satisfies G^2 = A" % (item, key[:2]),
              matmul(G, G) == A)
        check("item %d key %s stored rep has the target class key" % (item, key[:2]),
              class_key(G) == key)

        orbit = set()
        for (perm, signs) in elems:
            # Leading 4x4 of the conjugate only (cheap pre-filter).
            lead = tuple(tuple(signs[i] * signs[j] * G[perm[i]][perm[j]]
                               for j in range(4)) for i in range(4))
            if lead != prefix:
                continue
            Gp = group_n.conj_matrix(G, perm, signs)
            Gp = tuple(tuple(r) for r in Gp)
            if class_key(Gp) != key:
                continue
            orbit.add(Gp)

        # Verify every orbit matrix is a genuine solution of the same item.
        for M in orbit:
            assert matmul(M, M) == A, "orbit matrix fails G^2 = A"
            assert tuple(tuple(r) for r in (row[:4] for row in M[:4])) == prefix

        checksum = sum(hash_intmat(M) for M in orbit) & M64
        covered = (len(orbit) == target_count and checksum == rec["checksum"])
        summary.append({
            "item": item, "key": {"nnz": key[0], "support": key[1], "ranks": list(key[2])},
            "class_count": target_count, "class_checksum": rec["checksum"],
            "orbit_size": len(orbit), "orbit_checksum": checksum,
            "covered": covered,
        })
        # Store every materialized orbit (covered or partial): all are genuine
        # class members and all get Garden-classified; the 33,696 total
        # population spans item 52's 12 prefix-orbit mates (12x) plus item 204.
        all_mats["%d/%d/%d" % (item, key[0], key[1])] = sorted(orbit)
        print("item %3d  nnz=%2d sup=%3d  class=%5d  orbit=%5d  checksum %s  %s"
              % (item, key[0], key[1], target_count, len(orbit),
                 "MATCH" if checksum == rec["checksum"] else "DIFFER",
                 "COVERED" if covered else "PARTIAL"))

    n_cov = sum(1 for s in summary if s["covered"])
    n_mat = sum(s["orbit_size"] for s in summary)
    print()
    print("classes fully materialized by group action: %d/9" % n_cov)
    print("matrices materialized without search: %d of the 4,392 in items 52+204"
          % n_mat)
    print("search gap (needs Phase 1 dump or GPU): %d"
          % (4392 - n_mat))

    # ---- payoff: Garden classification over the materialized population ----
    per_tag = {}
    qual = 0
    tested = 0
    for tag, mats in sorted(all_mats.items()):
        q = sum(1 for M in mats if garden_bucket(M) == 1)
        per_tag[tag] = {"members": len(mats), "qualify": q, "fail": len(mats) - q}
        qual += q
        tested += len(mats)
    print("Garden classification over %d materialized matrices: %d qualify (bucket 1)"
          % (tested, qual))
    for tag, r in sorted(per_tag.items()):
        print("  %-14s members=%4d  qualify=%4d  fail=%4d"
              % (tag, r["members"], r["qualify"], r["fail"]))

    json.dump({"summary": summary,
               "qualified_bucket1": qual,
               "tested": tested,
               "per_tag": per_tag,
               "matrices": {k: [list(r) for r in v] for k, v in all_mats.items()}},
              open(os.path.join(OUT_DIR, "orbit-coverage-and-garden-test.json"), "w"),
              indent=1)
    print("artifacts: %s" % OUT_DIR)
    print("ALL CHECKS PASSED" if all(checks) else "CHECK FAILURES ABOVE")


if __name__ == "__main__":
    main()
