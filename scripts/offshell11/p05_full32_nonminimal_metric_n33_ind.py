#!/usr/bin/env python3
"""One bounded ordered independent-axis N33 contraction."""
from fractions import Fraction as Q
from hashlib import sha256
from math import comb, factorial
from pathlib import Path
import argparse
import json
import shutil
import subprocess

import numpy as np

import p05_full32_nonminimal_metric_n42_reversal as R

T, O, V, I, N, A, P = R.T, R.O, R.V, R.I, R.Native, R.A, R.P
FILES = {
    "p05_full32_nonminimal_metric_n42_reversal-20261203.json":
        "665085dd7f7ebf559baf08af22ae5ce42f451c64c2972f8100270be03becf2a0",
    "p05_full32_metric_independent_axis_transfer-20261203.json":
        "16e47bf28df5eecc624ee24034321a0c6183667c2cfd3856c51ccf8ef3439e72",
    "p05_full32_nonminimal_metric_frame_contraction-20261203.json":
        "9e3c49b94747d8c6c1362dc553e5705b0b022c0216ee62f637d724eff2ffce04",
}
MATRIX_HASH = "2ad5cdec759e564687d3426c350766bdc16389214e61e0a5db64ec5e82971ff8"
HERE = Path(__file__).resolve().parent
RESERVE = 16 * 1024**2


def radial_control(coef):
    # Check the literal T^3 coefficient on each x^n, n=0..6.
    rows = []
    for n in range(7):
        def c(f):
            g = [0] * len(f)
            for j, a in enumerate(f):
                g[j] += j * (j + 8) * a
                if j >= 2:
                    g[j - 2] -= j * (j - 1) * a
            return g

        f = [0] * n + [1]
        val = Q(0)
        for a in coef:
            val += a * sum(f)
            f = c(f)
        lhs = sum((-1)**j * comb(n, j) * comb(6-n, 3-j)
                  for j in range(n+1) if 0 <= 3-j <= 6-n)
        assert val == lhs and (not n % 2 or lhs == 0)
        rows.append(lhs)
    modes = [str(sum(a * (n*(n+8))**j for j, a in enumerate(coef))) for n in range(7)]
    assert modes[1::2] == ["0", "0", "0"]
    return {"literal_coefficients_on_monomials": rows, "zonal_eigenvalues": modes}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workdir", required=True, type=Path)
    root = ap.parse_args().workdir.resolve()
    root.mkdir(parents=True, exist_ok=False)
    lock = root / "exclusive.lock"
    lock.write_text("one N33 run\n")
    receipt = root / "receipt.json"
    out = {"schema": "p05-full32-nonminimal-metric-n33-ind-v1",
           "prime": P, "disk_cap_bytes": O.DISK_CAP, "pair_work_cap_per_power": O.WORK_CAP,
           "live_request_cap": T.CAP, "bound_receipt_sha256": FILES, "stages": []}

    def save():
        tmp = receipt.with_suffix(".new")
        tmp.write_text(json.dumps(out, indent=2) + "\n")
        tmp.replace(receipt)

    def record(d):
        out["stages"].append(d)
        save()
        T.report(str(d))

    def budget(stage):
        return O.DISK_CAP - O.outside_bytes(root, stage) - RESERVE

    try:
        assert shutil.disk_usage(root).free > O.DISK_CAP + 1024**3
        frame = {}
        for k, h in FILES.items():
            file = R.DIR / k
            assert T.hfile(file) == h
            if "frame_contraction" in k:
                frame = json.loads(file.read_text())
        assert frame
        folder, fn = "h_spinor_1760_physical_join_v1", "device_report.json.basis.bin"
        assert T.hfile(A.R / folder / fn) == A.BINDS[f"{folder}/{fn}"]
        G = A.load(folder, 16392, (11, 32, 32), "i1", b"H1760MJ1", fn).astype(np.int64)
        C = A.load(folder, 16392+11264, (32, 32), "i1", b"H1760MJ1", fn).astype(np.int64)
        assert np.array_equal((C @ (G[0]-G[1]))[16:,16:], 2*np.eye(16, dtype=int))
        full, cnt = V.build(G)
        rows = full.splitlines()
        ngrp, nker = map(int, rows[0].split())
        end = 1 + 32*ngrp + nker + 2 + sum(cnt)
        tab = "\n".join(rows[:end]) + "\n"
        assert int(rows[end]) == 4
        data = []
        for line in rows[end+1:end+5]:
            *s, c = map(int, line.split())
            data.append((I.pack(s), c))
        src = root / "seed.bin"
        src.write_bytes(b"".join(T.ITEM.pack(k, c) for k, c in sorted(data)))
        coef = V.coefficient_poly_order3()
        out.update(preflight=radial_control(coef), angular_table_sha256=sha256(tab.encode()).hexdigest(),
                   adjoint_execution_order=["B", "A"], B_reaches=[10,8,6], A_reaches=[4,2,0],
                   seed_sha256=T.hfile(src))
        save()
        exe = root / "online"
        subprocess.run(["clang++", "-O3", "-std=c++17", str(HERE /
                        "p05_full32_nonminimal_metric_n32_online.cpp"), "-o", str(exe)], check=True)
        for name, axis, reaches, final_reach in (("B",1,[10,8,6],6), ("A",0,[4,2,0],0)):
            parts = [src]
            for power, reach in enumerate(reaches, 1):
                stage = root / f"{name}{power}"
                cap = budget(stage)
                if cap <= 0:
                    raise I.Resource(f"{name}{power} stage has no disk headroom")
                dest, d = O.invoke(exe, parts[-1], stage, tab, axis, reach, cap)
                record(dict(d, stage=stage.name, reach=reach, stage_cap=cap))
                if dest is None:
                    raise I.Resource(f"{name}{power} stopped at its durable manifest")
                if name == "B" and power <= 2:
                    # Reduced exact control, both backwards bounds are loose on these powers.
                    assert d["final_sha256"] == (
                        "f5a6e21f4892dd60bc056840834bc0fe7b74dd4f93d43c6c1f9a8588a7f5e609",
                        "6b40296c053e32449dbc0b435ea9e64b3a5750f4e9c63afd2c5301c1ea6e0623",
                    )[power-1]
                parts.append(dest)
            avail = budget(root/"unused")
            if sum(f.stat().st_size for f in parts) > avail:
                raise I.Resource(f"{name} polynomial merge disk forecast")
            src = root / f"poly-{name}.bin"
            # A weighted ordered merge needs no separate scratch for the summands.
            from heapq import merge
            from itertools import groupby

            def weighted(f, a):
                m = V.rp(a)
                for k,c in T.items(f):
                    if I.limit_distance(k) <= final_reach:
                        yield k,c*m

            with src.open("wb", buffering=1 << 20) as f:
                for k, values in groupby(merge(*(weighted(f,a) for f,a in zip(parts,coef)),
                                               key=lambda item:item[0]), key=lambda item:item[0]):
                    c = sum(x for _,x in values) % P
                    if c:
                        f.write(T.ITEM.pack(k,c))
            record({"stage": f"poly-{name}", "terms": src.stat().st_size//12, "sha256": T.hfile(src)})
        native = root / "native"
        subprocess.run(["clang++", "-O3", "-std=c++17", str(HERE /
                        "p05_full32_nonminimal_metric_n32_native.cpp"), "-o", str(native)], check=True)
        mat = Path("/tmp/p05_n31_stream_20261203/cofactor-matrices.txt")
        assert T.hfile(mat) == MATRIX_HASH
        (root/"cofactor-matrices.txt").hardlink_to(mat)
        ntab = N.env(C)
        for mode in ("top", "requests"):
            stage = root/mode
            cap = budget(stage)
            if cap <= 0:
                raise I.Resource(f"{mode} stage has no disk headroom")
            dest,d = N.run(native,mode,src,stage,ntab,cap)
            record(dict(d,stage=mode,stage_cap=cap))
            if dest is None:
                raise I.Resource(f"{mode} stopped at its durable manifest")
            src = dest
        meta = {"sha256": T.hfile(src), "requests": src.stat().st_size//12}
        out["request_manifest"] = meta
        save()
        raw, ver, ch, m = T.evaluate(root,src,meta)
        denom = frame["finite_comparison_common_denominator"]
        ind = -raw * pow(16*denom, -1, P) % P
        orth = 26824 * (ind-2715) % P
        ranges = (root/"cofactor-checkpoints.jsonl").read_text().splitlines()
        out.update(raw_N33=raw, independent_N33=ind, orthogonal_N33=orth, cofactor_ranges=len(ranges),
                   cofactor_complete_half_open_range=[0, meta["requests"]],
                   integer_reference_checks=ver, cofactor_checkpoints_sha256=ch,
                   cofactor_matrices_sha256=m, scope="N33 only")
    except I.Resource as e:
        out.update(blocker=str(e), scope="Bounded stop; no N33 scalar")
    except Exception as e:
        out.update(blocker=repr(e), scope="Execution stopped; see traceback and durable stages")
        raise
    finally:
        save()
        lock.unlink()
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
