#!/usr/bin/env python3
"""Seal and unlink only the two authorized failed-transaction N33 spills."""
from argparse import ArgumentParser
from pathlib import Path
import json
import os
import shutil
import stat
import subprocess

import p05_full32_nonminimal_metric_n33_ind as D

BASE = Path("/tmp/p05_n33_ind_20261203").resolve()
NAMES = {"run-4679.bin":455365464,"run-4680.bin":1606915620}
ORIGINAL = "69dad3f06c073900ee62dfbd1d6b4b961e577c9236b248fc5e3fbada7fbe0316"
MANIFEST = "eec9a0cf187f6ea0fbd4ab6d24e94cc8abb5d0d410d30e5cf33feba8d17ec052"


def quiet():
    proc=subprocess.run(["/usr/sbin/lsof","-nP","+D",str(BASE)],
                        capture_output=True,text=True)
    if proc.returncode!=1 or proc.stdout or proc.stderr:
        raise RuntimeError(f"direct workdir open-file evidence: {proc.returncode} {proc.stdout} {proc.stderr}")
    p=subprocess.run(["/bin/ps","-axo","pid=,comm=,args="],capture_output=True,text=True,check=True)
    for row in p.stdout.splitlines():
        pid,command,*args=row.split(maxsplit=2)
        if int(pid)==os.getpid():
            continue
        exe=Path(command).name
        if exe in ("online","native","spin-power","cofactor","Python","python3"):
            if args and any(s in args[0] for s in (
                    "p05_n33_ind_20261203","p05_n33_spin_run_20261203")):
                raise RuntimeError(f"conflicting process {row}")
    return {"lsof_exit":1,"open_entries":0,"relevant_process_matches":0}


def ident(p):
    s=p.lstat()
    assert stat.S_ISREG(s.st_mode) and not p.is_symlink()
    return {"size":s.st_size,"device":s.st_dev,"inode":s.st_ino,"links":s.st_nlink,
            "owner":s.st_uid,"mtime_ns":s.st_mtime_ns,"ctime_ns":s.st_ctime_ns}


def check_committed(stage, expected):
    m=stage/"manifest"
    assert D.T.hfile(m)==MANIFEST
    h,*rows=m.read_text().splitlines()
    bind,n,work,nextid,commits,peak,final,k=h.split()
    assert [n,work,nextid,commits,final,k]==["4144229","1885693923","4676","4095","0","28"]
    a=[]
    for row in rows:
        level,i,nr=map(int,row.split())
        f=stage/f"run-{i}.bin"
        q=ident(f)
        assert i<int(nextid) and f.name not in NAMES and q["size"]==12*nr
        sha=D.T.hfile(f)
        assert sha==expected[f.name]["sha256"] and nr==expected[f.name]["terms"]
        assert ident(f)==q
        a.append((f.name,sha))
    assert len(a)==len({f for f,_ in a})==len(expected)==28
    assert not (stage/"manifest.new").exists()
    return dict(a)


def safe_references(stage):
    refs={}
    for root in Path("/tmp").glob("p05_n33*"):
        if not root.is_dir():
            continue
        for m in sorted(root.rglob("manifest*")):
            # Native v1 uses sibling run-ID resolution, not cross-stage names.
            s=m.read_text()
            if any(n in s for n in NAMES):
                raise RuntimeError(f"scratch basename referenced in {m}")
            if m.parent.resolve()==stage:
                ids={int(s.split()[1]) for s in s.splitlines()[1:]}
                assert not ids & {4679,4680}
            refs[str(m.resolve())]=D.T.hfile(m)
    return refs


def persist(out,q):
    pending=out.with_suffix(".pending")
    with pending.open("w") as f:
        json.dump(q,f,indent=2)
        f.write("\n")
        f.flush()
        os.fsync(f.fileno())
    pending.replace(out)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--receipt",type=Path,required=True)
    x=p.parse_args()
    assert not x.receipt.exists()
    stage=BASE/"A1"
    assert stage.is_dir() and stage.resolve().parent==BASE
    src=D.R.DIR/"p05_full32_nonminimal_metric_n33_ind-20261203.json"
    assert D.T.hfile(src)==ORIGINAL
    prv=json.loads(src.read_text())
    c=prv["read_only_split_cost"]["checkpoint"]
    assert c["manifest_sha256"]==MANIFEST and set(c["uncommitted_files"])==set(NAMES)
    assert prv["stages"][-1]["status"]=="bounded_stop"
    log=Path("/tmp/p05_n33_ind_20261203.stderr")
    logbytes=log.read_text()
    assert "online disk cap; restart from the last manifest, not current input 4144865" in logbytes
    assert MANIFEST in logbytes and "6285491772" in logbytes

    # The same exclusive namespace used by the direct driver; no R/W job can join it.
    lock=BASE/"exclusive.lock"
    with lock.open("x") as f:
        f.write("authorized orphan verification and unlink only\n")
    try:
        q=quiet()
        saved=check_committed(stage,{z["name"]:z for z in c["runs"]})
        refs=safe_references(stage)
        assert set(p.name for p in stage.glob("run-*.bin"))-set(saved)==set(NAMES)
        scraps={}
        for name,n in NAMES.items():
            f=stage/name
            d=ident(f)
            assert d["size"]==n and d["links"]==1 and d["owner"]==os.getuid()
            assert d["inode"]>0 and (int(f.stem.split("-")[1])>=4676)
            assert d["mtime_ns"]>= (stage/"manifest").stat().st_mtime_ns
            scraps[name]=dict(d,sha256=D.T.hfile(f))
            assert ident(f)==d
        assert len({(z["device"],z["inode"]) for z in scraps.values()})==2
        size0=D.O.outside_bytes(BASE,BASE/"unused")
        disk0=shutil.disk_usage(BASE).free
        q1=quiet()
        d=dict(schema="p05-n33-authorized-orphan-unlink-v1",scope="verified, pending unlink",
               bound_direct_receipt_sha256=ORIGINAL,failed_driver_log_sha256=D.T.hfile(log),
               manifest_sha256=MANIFEST,committed_runs=saved,
               other_manifest_hashes=refs,open_checks=[q,q1],orphan_files=scraps,
               prior_workdir_bytes_without_lock=size0-lock.stat().st_size,filesystem_free_before=disk0)
        persist(x.receipt,d)  # Seal hashes before either unlink.
        assert D.T.hfile(stage/"manifest")==MANIFEST
        fd=os.open(stage,os.O_RDONLY|os.O_DIRECTORY)
        try:
            for name in NAMES:
                f=stage/name
                z=scraps[name]
                assert ident(f)=={k:v for k,v in z.items() if k!="sha256"}
                os.unlink(name,dir_fd=fd)
        finally:
            os.close(fd)
        assert not any((stage/name).exists() for name in NAMES)
        assert saved==check_committed(stage,{z["name"]:z for z in c["runs"]})
        assert refs==safe_references(stage) and D.T.hfile(src)==ORIGINAL
        size1=D.O.outside_bytes(BASE,BASE/"unused")
        freed=sum(NAMES.values())
        assert size0-size1==freed
        after=size1-lock.stat().st_size
        d.update(scope="unlinked only the two named uncommitted orphan spills",
                 unlinked_bytes=freed,committed_run_hashes_after_match=True,
                 workdir_bytes_after=after,headroom_after=D.O.DISK_CAP-after,
                 filesystem_free_after=shutil.disk_usage(BASE).free)
        persist(x.receipt,d)
    finally:
        lock.unlink()


if __name__=="__main__":
    main()
