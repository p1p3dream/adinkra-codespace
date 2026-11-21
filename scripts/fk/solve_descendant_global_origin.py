#!/usr/bin/env python3
"""Full polynomial prolongation of the unchanged matter identity, including p=0.

Use full curvatures, not transverse potentials, so no chart denominators enter.
Unknowns are ordered by the exact signed-permutation Clifford grading.
"""

import argparse
import ctypes as C
from concurrent.futures import ProcessPoolExecutor
import hashlib
from itertools import combinations
import json
from math import lcm
from pathlib import Path

import numpy as np

from solve_descendant_prolongations import Q, add, axpy, echelon
from verify_primitive_curvature_local_resolution import clifford, wedge


def masks(k):
    return [sum(1 << i for i in s) for s in combinations(range(11), k)]


class Global:
    def __init__(self, fixture, flint=None):
        self.flint = flint
        self.g = fixture["gamma_columns"]
        self.b = fixture["translation_i_coefficients"]
        self.bs = fixture["translation_xor"]
        self.gx = [c[0][0] for c in self.g]
        for axis, line in enumerate(self.g):
            assert all(t == s ^ self.gx[axis] and x in (-1, 1)
                       for s, (t, x) in enumerate(line))
        self.rr = masks(2)
        self.gg = masks(4)
        self.flips = [self.xor(m) for m in range(2048)]
        ggix = {m: j for j, m in enumerate(self.gg)}
        self.m = [[[] for _ in range(32)] for _ in self.gg]
        for r, mask in enumerate(self.rr):
            for s in range(32):
                z = {(mask, s): 1}
                for (gm, a), v in clifford(self.g, clifford(self.g, z, True), True).items():
                    assert a ^ s == self.flips[gm] ^ self.flips[mask]
                    assert v in (-2, 2)
                    self.m[ggix[gm]][a].append((r, s, v//2))
        assert [len(self.m[i][0]) for i in range(len(self.gg))] == [6]*330

    def xor(self, mask):
        out = 0
        for a in range(11):
            if mask & (1 << a):
                out ^= self.gx[a]
        return out

    def covariance(self):
        def spin_product(g1, g2, s):
            t, x = g2[s]
            out, y = g1[t]
            return out, x*y

        # B(p) = Gamma_0^upper times slash with the time coefficient flipped.
        # B^sharp(p) = Gamma_0^upper times slash(p), and
        # B^sharp(p) B(p) = p^2 I by the Clifford relations.
        for v in range(11):
            for s in range(32):
                t, x = spin_product(self.g[0], self.g[v], s)
                assert all(self.b[r][s][v] == (x * (-1 if v == 0 else 1) if r == t else 0)
                           for r in range(32))

        tested = {"translation_cells": 0, "M_entries": 0, "gamma_cells": 0}
        shifts = {0}
        generators = []
        for a in range(1, 10):
            h = self.gx[a] ^ self.gx[10]
            if h in shifts:
                continue
            shifts |= {k ^ h for k in shifts}
            generators.append(a)
            spin = [spin_product(self.g[a], self.g[10], s) for s in range(32)]
            assert [t for t,_ in spin] == [s ^ h for s in range(32)]
            flipaxes = (1 << a) | (1 << 10)
            signs = [(-1)**((m & flipaxes).bit_count()) for m in range(2048)]
            for v in range(11):
                for s in range(32):
                    t,x = spin_product(spin,self.g[v],s)
                    u,y = spin_product(self.g[v],spin,s)
                    assert t == u and x == signs[1<<v]*y
                    tested["gamma_cells"] += 1
            for s in range(32):
                u,x = spin[s]
                for t in range(32):
                    v,y = spin[t]
                    for axis in range(11):
                        assert self.b[u][v][axis] == x*y*signs[1<<axis]*self.b[s][t][axis]
                        tested["translation_cells"] += 1
            for k, gmask in enumerate(self.gg):
                for d in range(32):
                    out, coeff = spin[d]
                    row = {(r,s):x for r,s,x in self.m[k][out]}
                    for r,s,x in self.m[k][d]:
                        u, y = spin[s]
                        z = x*y*coeff*signs[gmask]*signs[self.rr[r]]
                        assert row[(r,u)] == z
                        tested["M_entries"] += 1
        assert len(shifts) == 32
        return {"spin_rotation_axes": generators, "covered_sectors": len(shifts), **tested}

    def first_rows(self, sigma):
        for j, gm in enumerate(self.gg):
            flip = self.flips[gm] ^ sigma
            for a in range(32):
                b = a ^ flip
                if a > b:
                    continue
                row = {}
                for d, out in ((a, b), (b, a)):
                    for r, s, v in self.m[j][out]:
                        assert d ^ s ^ self.flips[self.rr[r]] == sigma
                        add(row, 32*r+d, v)
                for v, d in enumerate(self.b[a][b]):
                    if d:
                        assert self.bs[v] ^ self.flips[gm] == sigma
                        add(row, 1760+330*v+j, -d)
                yield row

    def first(self, sigma):
        n = 1760
        pivots, conditions = eliminate(self.first_rows(sigma), n, self.flint)
        free = [j for j in range(n) if j not in pivots]
        x = [{j: Q(1)} if j not in pivots else {} for j in range(n)]
        for j in sorted(pivots, reverse=True):
            for k, value in pivots[j].items():
                if k > j:
                    if k < n:
                        axpy(x[j], x[k], -value)
                    else:
                        add(x[j], k, -value)
        if self.flint:
            replay_first_integer(self.first_rows(sigma), n, x, conditions)
        else:
            for row in self.first_rows(sigma):
                residual = {}
                for j, c in row.items():
                    if j < n:
                        axpy(residual, x[j], c)
                    else:
                        add(residual, j, c)
                assert not reduce_row(residual, conditions)
        return free, x, [{j-n: c for j, c in r.items()} for r in conditions.values()]

    def r_spin(self, shift, v, r):
        return shift ^ self.bs[v] ^ self.flips[self.rr[r]]

    def pMR(self, row, target, tau, pos, coeff, a):
        v, j = divmod(pos, 330)
        for r, s, z in self.m[j][a]:
            assert s == self.r_spin(tau, v, r)
            add(row, target+55*v+r, z*coeff)

    def first_derivative_conditions(self, first, tau):
        for a in range(32):
            for expr in first[tau ^ a][2]:
                row = {}
                for pos, x in expr.items():
                    self.pMR(row, 0, tau, pos, x, a)
                yield row

    def closure(self, tau):
        for form in masks(3):
            row = {}
            for a in range(11):
                bit = 1 << a
                if not (form & bit):
                    continue
                r = self.rr.index(form ^ bit)
                assert self.r_spin(tau, a, r) == tau ^ self.gx[0] ^ self.flips[form]
                add(row, 55*a+r, (-1)**((form & (bit-1)).bit_count()))
            yield row

    def dirac(self, tau):
        for r in range(55):
            row = {}
            for v in range(11):
                spin = self.r_spin(tau, v, r)
                dst, c = self.g[v][spin]
                assert dst == tau ^ self.gx[0] ^ self.flips[self.rr[r]]
                add(row, 55*v+r, c)
            yield row

    def euler_curl(self, tau):
        axes = [tuple(int(a == b) for b in range(11)) for a in range(11)]
        rr_index = {m:j for j,m in enumerate(self.rr)}
        W = lambda z: clifford(self.g,z,True)
        T = lambda z: clifford(self.g,z,False)
        rows = [{} for _ in range(55)]
        for a, axis in enumerate(axes):
            for j, rm in enumerate(self.rr):
                s = self.r_spin(tau,a,j)
                r = {(rm,s):1}
                euler = W(T(T(r)))
                axpy(euler,T(r),-2)
                for (form,t),c in wedge(axis,euler).items():
                    assert t == tau ^ self.gx[0] ^ self.flips[form]
                    rows[rr_index[form]][a*55+j] = c
        return rows

    def transport_pR(self, basis, origin):
        spaces = {origin: list(basis.values())}
        for a in (1, 2, 3, 4, 6):
            shift = self.gx[a] ^ self.gx[10]
            entries = list(spaces.items())
            for tau, rows in entries:
                target = tau ^ shift
                assert target not in spaces
                result = []
                for row in rows:
                    out = {}
                    for pos,c in row.items():
                        v, r = divmod(pos, 55)
                        s = self.r_spin(tau, v, r)
                        u,x = self.g[10][s]
                        caret,y = self.g[a][u]
                        assert caret == self.r_spin(target, v, r)
                        flipmask = (1 << a) | (1 << 10)
                        out[pos] = c*x*y*(-1)**((flipmask & ((1<<v) ^ self.rr[r])).bit_count())
                    result.append(out)
                spaces[target] = result
        assert len(spaces) == 32
        return spaces

    @staticmethod
    def quadratic_slot(a, b, form, width):
        x,y = sorted((a,b))
        return (y*(y+1)//2+x)*width+form

    def qR_from_linear_rows(self, tau, spaces):
        rows = []
        for a in range(11):
            for row in spaces[tau ^ self.bs[a]]:
                rows.append({self.quadratic_slot(a,v,r,55):c for j,c in row.items()
                             for v,r in [divmod(j,55)]})
        basis = echelon(rows)
        targets = [self.q_row(r,55) for r in range(55)]
        unknown = [r for r, row in enumerate(targets) if reduce_row(row,basis)]
        return {"p_squared_R_quadratic_rows":len(rows), "p_squared_R_rank":len(basis),
                "p_squared_R_unproved_rows":unknown}

    def q_row(self, r, width):
        return {self.quadratic_slot(a,a,r,width): (-1 if a==0 else 1) for a in range(11)}

    def qG_rows(self, sigma, first, spaces):
        xsets = [first[sigma ^ self.bs[v]][1] for v in range(11)]
        offsets, n = [], 0
        for v in range(11):
            free = first[sigma ^ self.bs[v]][0]
            offsets.append({j:n+i for i,j in enumerate(free)})
            n += len(free)
        all_rows = []
        for a in range(32):
            for pR in spaces[sigma ^ a]:
                row = {}
                for j,c in pR.items():
                    v, r = divmod(j,55)
                    for k,z in xsets[v][r*32+a].items():
                        if k<1760:
                            add(row,offsets[v][k],c*z)
                        else:
                            w,g = divmod(k-1760,330)
                            add(row,n+self.quadratic_slot(v,w,g,330),c*z)
                all_rows.append(row)
        ggix = {m:j for j,m in enumerate(self.gg)}
        for form in masks(5):
            for a in range(11):
                if self.gx[0] ^ self.flips[form] ^ self.bs[a] != sigma:
                    continue
                row = {}
                for v in range(11):
                    bit = 1<<v
                    if form&bit:
                        g = ggix[form^bit]
                        j = n+self.quadratic_slot(v,a,g,330)
                        add(row,j,(-1)**((form&(bit-1)).bit_count()))
                all_rows.append(row)
        return n, all_rows

    def qG_from_linear_rows(self, sigma, first, spaces):
        n, rows = self.qG_rows(sigma,first,spaces)
        aux, residual = eliminate(rows,n,self.flint)
        target_rows = [g for g, m in enumerate(self.gg) if self.flips[m]==sigma]
        unknown = [g for g in target_rows if reduce_row({
                n+k:v for k,v in self.q_row(g,330).items()},residual)]
        return {"sigma":sigma, "rows":len(rows), "auxiliary_columns":n,
                "auxiliary_rank":len(aux),"projected_rank":len(residual),
                "tests":len(target_rows), "p_squared_G_unproved_rows":unknown}

    def second_rows(self, first, tau):
        by_a = [[None, None] for _ in range(32)]
        n = 0
        for a in range(32):
            free, x, _ = first[tau ^ a]
            by_a[a] = ({j: n+i for i,j in enumerate(free)}, x)
            n += len(free)
        for a in range(32):
            for b in range(a, 32):
                for r, rm in enumerate(self.rr):
                    f = tau ^ a ^ b ^ self.flips[rm]
                    row = {}
                    for d, e in ((a, b), (b, a)):
                        free_map, x = by_a[d]
                        for j, c in x[r*32+e].items():
                            if j < 1760:
                                add(row, free_map[j], c)
                            else:
                                self.pMR(row, n, tau, j-1760, c, d)
                    for v, c in enumerate(self.b[a][b]):
                        if c:
                            assert f == self.r_spin(tau, v, r)
                            add(row, n+55*v+r, -c)
                    yield row


def reduce_row(row, pivots):
    row = dict(row)
    for j in sorted(pivots.keys() & row.keys()):
        # The pivot update can also create larger new keys, so continue below.
        if j in row:
            axpy(row, pivots[j], -row[j])
    while (common := pivots.keys() & row.keys()):
        j = min(common)
        axpy(row, pivots[j], -row[j])
    return row


def replay_first_integer(rows, n, x, conditions):
    rows = list(rows)
    size = max(n-1, *(max(r, default=0) for r in rows))+1
    scale = lcm(*(v.denominator for row in x for v in row.values()),
                *(v.denominator for row in conditions.values() for v in row.values()))
    image = np.zeros((size,size), dtype=np.int64)
    for i in range(size):
        if i < n:
            row = x[i]
        elif i in conditions:
            row = {k: -v for k, v in conditions[i].items() if k != i}
        else:
            row = {i: Q(1)}
        for j,v in row.items():
            image[i,j] = int(scale*v)
    max_slot = max(abs(int(image.min())), abs(int(image.max())))
    assert max_slot*max(sum(abs(v) for v in r.values()) for r in rows) <= 2**63-1
    for row in rows:
        out = np.zeros(size, dtype=np.int64)
        for j,c in row.items():
            out += c*image[j]
        assert not out.any()


def eliminate_flint(rows, n, lib, select_prime=None):
    native = C.CDLL(str(lib))
    a = native.fk_integer_rref
    a.restype = C.c_long
    a.argtypes = [C.c_long, C.c_long, C.c_void_p, C.c_void_p, C.c_void_p]
    rows = [row for row in rows if row]
    columns = sorted(set().union(*(r.keys() for r in rows)))
    ix = {c:i for i,c in enumerate(columns)}
    raw = np.zeros((len(rows),len(columns)),dtype=np.int64)
    for i,row in enumerate(rows):
        scale = lcm(*(Q(c).denominator for c in row.values()))
        for j,c in row.items():
            v = scale*c
            assert abs(v) <= 2**63-1
            raw[i,ix[j]] = int(v)
    if select_prime:
        choose = native.fk_select_integer_rows
        choose.restype = C.c_long
        choose.argtypes = [C.c_long, C.c_long, C.c_void_p, C.c_ulong, C.c_void_p]
        ids = np.zeros(len(rows), dtype=np.int64)
        count = choose(*raw.shape, raw.ctypes.data, select_prime, ids.ctypes.data)
        ids = ids[:count]
        assert 0 < count <= min(raw.shape) and len(set(ids)) == count
        assert min(ids) >= 0 and max(ids) < raw.shape[0]
        raw = np.ascontiguousarray(raw[ids,:])
        print(f"picked {count} original second rows modulo {select_prime}; solving over Q",
              flush=True)
    shape = (min(raw.shape),len(columns))
    z = np.zeros(shape,dtype=np.int64)
    d = np.zeros(shape,dtype=np.int64)
    rank = a(*raw.shape, raw.ctypes.data, z.ctypes.data, d.ctypes.data)
    assert 0 <= rank <= min(raw.shape)
    p, r = {}, {}
    for i in range(rank):
        nonzero = np.flatnonzero(z[i])
        row = {columns[j]: Q(int(z[i,j]),int(d[i,j])) for j in nonzero}
        pivot = min(row)
        assert row[pivot] == 1 and pivot not in p and pivot not in r
        (p if pivot<n else r)[pivot] = row
    return p, r


def eliminate(rows, n, flint=None):
    """Eliminate x first. The residual rows involve only formal pT."""
    if flint:
        return eliminate_flint(rows,n,flint)
    pivots, residual = {}, {}
    for initial in rows:
        row = dict(initial)
        while row:
            j = min(row)
            table = pivots if j < n else residual
            if j not in table:
                scale = Q(1, row[j])
                table[j] = {k: v*scale for k, v in row.items()}
                break
            axpy(row, table[j], -row[j])
    return pivots, residual


def first_arg(pair):
    g, sigma = pair
    out = g.first(sigma)
    print(f"first {sigma}: free x={len(out[0])}, pG constraints={len(out[2])}", flush=True)
    return out


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("fixture", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--tau", type=int, default=0)
    p.add_argument("--second", action="store_true")
    p.add_argument("--flint", type=Path, help="optional exact FLINT shared library")
    p.add_argument("--linear-basis", type=Path,
                   help="save the exact residual pivot basis on the formal pR coordinates")
    p.add_argument("--quadratic", action="store_true",
                   help="test p squared on both curvatures by one further polynomial prolongation")
    p.add_argument("--select-second", type=int,
                   help="choose original second-stage rows by modular LU before exact solve")
    args = p.parse_args()
    assert not args.select_second or (args.second and args.flint)
    assert not args.quadratic or args.second
    g = Global(json.loads(args.fixture.read_bytes()), args.flint)
    covariance = g.covariance()
    print("exact unprojected sector covariance:", covariance, flush=True)
    with ProcessPoolExecutor(args.jobs) as pool:
        first = list(pool.map(first_arg, ((g,sigma) for sigma in range(32))))
    tau = args.tau
    rows = list(g.first_derivative_conditions(first, tau))+list(g.closure(tau))
    prelim = echelon(rows)
    dirac_rows = list(g.dirac(tau))
    uncovered = [i for i,r in enumerate(dirac_rows) if reduce_row(r, prelim)]
    result = {
        "schema": "11d-unchanged-descendant-full-curvature-prolongation-v1",
        "fixture_sha256": sha(args.fixture),
        "first_free_x_by_sector": [len(f[0]) for f in first],
        "first_pG_constraints_by_sector": [len(f[2]) for f in first],
        "transported_spinor_sector": tau,
        "exact_sector_covariance": covariance,
        "preliminary_pR_rows": len(rows),
        "preliminary_pR_rank": len(prelim),
        "preliminary_unproved_dirac_rows": uncovered,
    }
    print(json.dumps(result), flush=True)
    args.output.write_text(json.dumps(result,indent=2)+"\n")
    if args.second:
        n = sum(len(f[0]) for f in first)
        if args.select_second:
            gauge, residual = eliminate_flint(
                g.second_rows(first, tau), n, args.flint, args.select_second
            )
        else:
            gauge, residual = eliminate(g.second_rows(first, tau), n, args.flint)
        final = echelon(rows+[{k-n:v for k,v in r.items()} for r in residual.values()])
        uncovered = [i for i,r in enumerate(dirac_rows) if reduce_row(r, final)]
        euler = g.euler_curl(tau)
        euler_unproved = [i for i,row in enumerate(euler) if reduce_row(row, final)]
        result.update({"selected_rows_prime":args.select_second,
                       "closed_plus_euler_curl_rank":len(echelon(rows+euler)),
                       "euler_curl_unproved_rows":euler_unproved,
                       "second_auxiliary_columns":n, "second_auxiliary_rank":len(gauge),
                       "second_raw_residual_rank":len(residual), "full_pR_rank":len(final),
                       "unproved_dirac_rows":uncovered})
        print(json.dumps(result), flush=True)
        if args.linear_basis:
            basis = [[[k,v.numerator,v.denominator] for k,v in sorted(row.items())]
                     for row in final.values()]
            args.linear_basis.write_text(json.dumps({
                "schema":"11d-global-polynomial-descendant-pR-basis-v1",
                "fixture_sha256":sha(args.fixture),"tau":tau,"rows":basis
            },separators=(",",":"))+"\n")
        if args.quadratic:
            spaces = g.transport_pR(final,tau)
            result.update(g.qR_from_linear_rows(tau,spaces))
            args.output.write_text(json.dumps(result,indent=2)+"\n")
            print("quadratic R result:", result["p_squared_R_unproved_rows"], flush=True)
            gs = []
            for sigma in range(32):
                block = g.qG_from_linear_rows(sigma,first,spaces)
                print("quadratic G block:", block, flush=True)
                gs.append(block)
                result["p_squared_G_blocks"] = gs
                args.output.write_text(json.dumps(result,indent=2)+"\n")
    args.output.write_text(json.dumps(result,indent=2)+"\n")


if __name__ == "__main__":
    main()
