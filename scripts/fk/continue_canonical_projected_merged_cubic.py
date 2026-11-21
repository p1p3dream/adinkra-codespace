#!/usr/bin/env python3
"""Finish exact selected cubic coverage without changing other running producers."""

from argparse import Namespace
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess as sp
import sys
import time

from seal_canonical_projected_merged_cubic_rank import certify


GIB = 1 << 30
MIB = 1 << 20
SLAB = GIB // 4
BASE = Path("/mnt/data/fk-complete-canonical-cubic.VBAXLlpY")
MAPS = "/home/brandon/adynkra-runs/second-momentum-full-maps-composite-20260824"
CMD = "adynkra-11d-second-momentum-p3-gpu-cubic-stream"
BIN = "target/release/adinkra-codespace"
TRIPLES = [0, 1, 10, 20, 75, 120]
CAP_RE = re.compile(r"persistent sparse workspace exceeds configured hard cap: resident=(\d+) additional=(\d+) cap=(\d+)")


def read(path):
    return json.loads(path.read_bytes())


def log(message):
    print(time.strftime("%FT%TZ", time.gmtime()), message, flush=True)


def live(pid, ticks):
    try:
        raw = (Path("/proc") / str(pid) / "stat").read_text()
        after_comm = raw.rsplit(")", 1)[1].split()
        return after_comm[0] not in ("Z", "X") and after_comm[19] == ticks
    except FileNotFoundError:
        return False


def one(root, group):
    choices = list(root.glob(f"cubic-g{group:02}-w*.json"))
    assert len(choices) == 1, f"missing or duplicate complete row artifact in {root}"
    return choices[0]


def fixed_env():
    env = {k:v for k,v in os.environ.items() if not k.startswith(("ADYNKRA_GPU_", "ADYNKRA_FK_"))}
    env.update({
        "LC_ALL":"C", "OMP_NUM_THREADS":"2", "OPENBLAS_NUM_THREADS":"2",
        "ADYNKRA_GPU_RESIDENT_CANONICAL_CUBIC":"1", "ADYNKRA_GPU_RESIDENT_CUBIC_HOOK":"1",
        "ADYNKRA_GPU_CANONICAL_CUBIC_BLOCK":"1", "ADYNKRA_GPU_CACHE_PREPARED_PBW":"1",
        "ADYNKRA_GPU_TIGHT_SPARSE_WORKSPACE":"1", "ADYNKRA_GPU_PRUNE_CANONICAL_WORDS":"1",
        "ADYNKRA_GPU_CANONICAL_CUBIC_TRIPLES":",".join(map(str,TRIPLES)),
    })
    return env


def completed_full(group):
    status = BASE / f"prefix-through-g{group}.json"
    if not status.is_file():
        return None
    path = one(BASE / f"complete-merged-g{group}", group)
    try:
        data = read(status)
    except json.JSONDecodeError:
        # Its author creates the file before filling the JSON, so do not
        # interpret one observation during publication as a failed source.
        time.sleep(1)
        data = read(status)
    item = data["groups"][str(group)]
    assert item["report_sha256"] == sha256(path.read_bytes()).hexdigest()
    return path, Path("complete-prefix") / f"terminal-g{group}.json", Path("-")


def active_full_group():
    for root in Path("/proc").iterdir():
        if not root.name.isdecimal():
            continue
        try:
            argv = (root/"cmdline").read_bytes().split(b"\0")
            if (len(argv) >= 5 and argv[1] == CMD.encode() and
                    argv[2] in (b"5",b"6",b"7",b"8",b"9") and
                    (root/"cwd").resolve() == BASE):
                return int(argv[2])
        except OSError:
            pass
    return None


def rank_snapshot(args, collected):
    args.source = [collected[n] for n in sorted(collected)]
    result = certify(args)
    path = Path(f"all-projected-{len(collected):02}-groups.json")
    with path.open("x", encoding="utf-8") as out:
        json.dump(result, out, indent=2, sort_keys=True)
        out.write("\n")
    log({"groups":len(collected),"columns":len(result["columns"]),
         "ranks":{p:v["rank"] for p,v in result["by_prime"].items()},"receipt":str(path)})
    return result


def cost(ledger, full):
    total = 0
    by_lane = full["raw_terms_by_lane"]
    for n, lane in zip(by_lane, ledger["lanes"], strict=True):
        visits = len(lane["retained_word_ordinals"])
        total += n * visits // lane["word_count"]
    return total


def main():
    assert Path.cwd().name.startswith("fk-complete-canonical-cubic-projection.")
    assert len(sys.argv) == 3
    late, ticks = int(sys.argv[1]), sys.argv[2]
    while live(late,ticks):
        time.sleep(12)
    assert Path("late-controller.exit").read_text().strip() == "0" and Path("projection-late-finished.utc").is_file()
    sp.run(["sha256sum","-c","built.sha256","projection-inputs.sha256","all-projection-inputs.sha256"],check=True)
    args = Namespace(manifest=Path("manifest.json"), b5_reference=Path("b5-canonical-reference.json"),
                     triples=TRIPLES, routed_selection=Path("routed/selection.json"),
                     routed_seal=Path("routed/full-raw-joint-minor-local.json"),
                     routed_manifest=Path("routed/p3-production-manifest.json"))
    routed = {x["group"]:Path("routed-source-reports")/x["path"]
              for x in read(args.routed_selection)["leading"]}
    assert set(routed) == set(range(44))
    collected = {}
    for g in range(5):
        collected[g] = (one(Path("complete-prefix"),g),Path("complete-prefix")/f"terminal-g{g}.json",Path("-"))
    for g in range(10,18):
        collected[g] = (one(Path(f"selected{g}"),g),Path("complete-prefix")/f"terminal-g{g}.json",
                        Path("ledger")/f"pair-support-g{g}.json")
    for g in (32,36):
        collected[g] = (one(Path(f"selected{g}-complete"),g),routed[g],Path("ledger")/f"pair-support-g{g}.json")
    for g in range(5,10):
        if (z := completed_full(g)) is not None:
            collected[g] = z
    pending = sorted(set(range(44))-set(collected))
    rank_snapshot(args,collected)
    env = fixed_env()
    with Path("remaining-ledgers.log").open("x") as out:
        sp.run([BIN,CMD,",".join(map(str,pending)),MAPS,"remaining-ledgers","all","0",str(4*GIB)],
               env={**env,"ADYNKRA_GPU_CANONICAL_PAIR_PREFLIGHT":"1"},stdout=out,stderr=sp.STDOUT,check=True)
    ledger = {g:Path("remaining-ledgers")/f"pair-support-g{g:02}.json" for g in pending}
    estimates = {g:cost(read(ledger[g]),read(routed[g])) for g in pending}
    Path("remaining-estimated-work.json").write_text(json.dumps(estimates,indent=2)+"\n")
    caps = {g:17*SLAB for g in pending}
    attempts = {g:0 for g in pending}
    defer_until = {g:0 for g in pending}
    while pending:
        adopted = False
        for g in [g for g in pending if g in range(5,10)]:
            if (z := completed_full(g)) is not None:
                collected[g] = z
                pending.remove(g)
                adopted = True
                log({"adopted_preserved_full_rows":g})
        if adopted:
            rank_snapshot(args,collected)
        if not pending:
            break
        free = int(sp.check_output(["nvidia-smi","--id=0","--query-gpu=memory.free",
                                    "--format=csv,noheader,nounits"],text=True).strip())
        busy = active_full_group()
        ready = [g for g in pending if g != busy and free >= caps[g]//MIB+1084
                 and time.monotonic() >= defer_until[g]]
        if not ready:
            time.sleep(15)
            continue
        g = min(ready,key=lambda i:(estimates[i],i))
        attempts[g] += 1
        out = Path(f"all-projected-g{g:02}-r{attempts[g]}")
        logfile = out.with_suffix(".log")
        log({"start_group":g,"attempt":attempts[g],"cap":caps[g],"free_mib":free,"cost_hint":estimates[g]})
        with logfile.open("x") as dst:
            ret = sp.run([BIN,CMD,str(g),MAPS,str(out),"all","0",str(caps[g])],
                         env=env,stdout=dst,stderr=sp.STDOUT).returncode
        if ret != 0:
            msg = logfile.read_text(errors="replace")
            if z := list(CAP_RE.finditer(msg)):
                resident, additional, _ = map(int,z[-1].groups())
                need = resident + additional + 5*SLAB
                caps[g] = max(caps[g]+SLAB,(need+SLAB-1)//SLAB*SLAB)
                if caps[g] > 8*GIB:
                    raise RuntimeError(f"group {g}: workspace would exceed 8 GiB")
                log({"workspace_retry_group":g,"new_cap":caps[g]})
                continue
            if "insufficient CUDA memory for persistent sparse workspace" in msg and attempts[g] < 6:
                defer_until[g] = time.monotonic()+120
                log({"shared_gpu_memory_defer_group":g})
                continue
            raise RuntimeError(f"group {g} stopped with status {ret}; consult {logfile}")
        collected[g] = (one(out,g),routed[g],ledger[g])
        pending.remove(g)
        rank_snapshot(args,collected)
    final = read(Path("all-projected-44-groups.json"))
    assert final["complete_77_coverage"]
    Path("all-projection-terminal.json").write_text(json.dumps({
        "verified_77_selected_columns":True, "ranks":{p:x["rank"] for p,x in final["by_prime"].items()},
        "physical_F_K_claim":False, "full_cubic_claim":False,
    },sort_keys=True)+"\n")


if __name__ == "__main__":
    main()
