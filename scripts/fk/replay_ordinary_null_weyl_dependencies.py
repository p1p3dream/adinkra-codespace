#!/usr/bin/env python3
"""Prepare and prove exact ordinary null-curvature combination residuals."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from math import gcd,isqrt,lcm,prod
from pathlib import Path
import subprocess
from struct import unpack
from tempfile import TemporaryDirectory
import numpy as np
from audit_p0_capture_and_weyl_scalar import DT,sid

P=[1073741783,1073741723,1073741719,1073741671,1073741663,1073741651,1073741567,1073741527]
assert all(p%4==3 and all(p%d for d in range(3,isqrt(p)+1,2)) for p in P)


def sha(f):
    h=sha256()
    with f.open("rb") as inp:
        for x in iter(lambda:inp.read(1<<20),b""):
            h.update(x)
    return h.hexdigest()


def prepare(args, vector, staging):
    s=json.loads(args.schedule.read_text())
    D=prod(P[:3])
    L1=0
    inputs=[]
    schedule_hash=sha(args.schedule)
    assert len({j for j,_,_ in vector})==len(vector)
    for j,x,y in vector:
        assert x*x+y*y!=0
        f=args.sources/f"exact-source-column-{j:02}.bin"
        c=json.loads(f.with_suffix(".json").read_text())
        q=s["columns"][j]
        w=s["channel_plans"][q["channel"]]["words"]
        assert c["column"]==j and c["producer_reciprocal_sha256"]==q["recoupling_sha256"]
        assert c["retained_word_ordinals"]==[k["word_ordinal"] for k in w]
        assert c["schedule_sha256"]==schedule_hash
        compressed=Path(str(f)+".zst")
        if compressed.exists():
            g=staging/f.name
            with g.open("xb") as outs:subprocess.run(["zstd","-qdc",compressed],stdout=outs,check=True)
            f=g
        assert sha(f)==c["rows_sha256"] and f.stat().st_size==23*c["compact_terms"]
        assert " " not in str(f)
        inputs.append(f"{f} "+" ".join(str(a % p) for p in P for a in (x,y)))
        # The CUDA lowering terminal arrays are coalesced: a coefficient
        # has at most one contribution from each exact, signed-i64 word.
        source_bound=(1<<63)*sum(abs(k["coefficient"]) for k in w)
        assert 2*source_bound<D
        actual_norm=0
        if c["compact_terms"]:
            z=np.memmap(f,dtype=DT,mode="r")
            for at in range(0,len(z),1<<18):
                block=z[at:at+(1<<18)]
                raw=block["lo"].view("<i8")
                if (np.all((raw<0)==(block["hi"]!=0))
                        and np.all((block["hi"]==0)|(block["hi"]==(1<<64)-1))
                        and int(raw.min())>-(1<<63)):
                    b=np.abs(raw)
                    limit=int(b.max())
                    assert limit<=source_bound
                    actual_norm+=int(b.sum()) if limit*len(b)<1<<63 else sum(map(int,b))
                else:
                    wide=[abs(sid(y)) for y in block]
                    assert max(wide)<=source_bound
                    actual_norm+=sum(wide)
            del z
        L1+=actual_norm*(abs(x)+abs(y))
    link=args.work/"weighted.txt"
    with link.open("x") as f:f.write("\n".join(inputs)+"\n")
    return L1,link


def check_null_chart(tables):
    # Expand the common denominator-two packet as integer numerators.
    # The CUDA loader uses this exact first-field packet for all fields.
    wire=tables.read_bytes()
    assert wire[:8]==b"X5EXACT1"
    p,=unpack("<I",wire[8:12])
    assert p==P[0]
    table=unpack("<24576I",wire[12:12+4*24576])
    def signed(n):
        assert n<p
        x=2*n%p
        return x if 2*x<p else x-p
    c=table[:2048]
    for j in range(32):
        assert sum(abs(signed(x)) for x in c[64*j:64*j+64])==1
    b=table[2048:]
    for j in range(32):
        for k in range(32):
            at=22*(32*j+k)
            z=tuple(map(signed,b[at:at+2]))
            if j<16 and k==15-j:
                assert z in ((0,2),(0,-2))
            else:
                assert not any(z)
    assert tuple(map(signed,b[22*15:22*15+2]))==(0,2)
    assert tuple(map(signed,b[22*480:22*480+2]))==(0,2)


def coefficient_bound(route,L1,curvature,literal=False):
    norms=[]
    denominators=[]
    for line in route.read_text().splitlines():
        depth,*row=map(int,line.split())
        w=row[:depth];m,r,d,x,u=row[depth:]
        denominators.extend((d,u))
        if curvature=="rarita":
            n=0
            while m:
                assert 1<=m&63<=32
                n+=1
                m>>=6
            assert n in (0,2,4)
            pbw=2**n
        else:
            assert m.bit_count() in ((1,) if curvature=="weyl" else (1,3))
            # Ordered triple costs <=8; the three pair contractions each
            # have bracket norm one and a remaining left D costs <=2.
            pbw=2 if m.bit_count()==1 else 14
        norms.append(pbw*(abs(Fraction(r,d))+abs(Fraction(x,u)))*prod(13 if j==5 else 9 for j in w))
    assert norms and (curvature!="weyl" or len(norms)==16)
    den=lcm(*denominators)
    # Charge normalization has L1 gain 1/2. M=(T0+T15)D*/(2i)
    # has L1 <= 2*||T||_1. A given right D_j sends each source
    # monomial to distinct masks with coefficients of norm one, so
    # each residual coefficient is bounded by 3*||T||_1.
    # Clearing the extra denominator 4 costs <=6 altogether; use 10.
    H=(1 if literal else 10)*L1*sum(norm*den for norm in norms)
    common=den if literal else 4*den
    assert int(H)==H and gcd(common,prod(P))==1 and H<prod(P)
    return int(H),common,len(norms)


def main():
    p=ArgumentParser(description=__doc__)
    for k in ("candidates","sources","schedule","route","tables","binary","work"):
        p.add_argument(k,type=Path)
    p.add_argument("free_column",type=int)
    p.add_argument("--curvature",choices=("weyl","four-form","rarita"),default="weyl")
    p.add_argument("--literal",action="store_true",help="test the unreduced operator, not a scalar-gauge residual")
    p.add_argument("--first-field-only",action="store_true",help="screen for a rank minor; do not certify a zero")
    p.add_argument("--stage-root",type=Path,help="optional local scratch root for staged streams")
    a=p.parse_args()
    if a.literal and a.curvature=="rarita":
        p.error("the closed-potential Rarita routes are only certified on the descended gauge variation")
    if a.first_field_only and (a.literal or a.curvature=="rarita"):
        p.error("the one-field rank screen uses the unordered scalar-gauge replay")
    for k,v in vars(a).items():
        if isinstance(v,Path):setattr(a,k,v.resolve())
    a.work.mkdir(exist_ok=True,parents=True)
    cands=json.loads(a.candidates.read_text())
    q,=(v for v in cands["vectors"] if v["free_column"]==a.free_column)
    v=q["vector"]
    check_null_chart(a.tables)
    f=a.work/"residual.jsonl"
    with TemporaryDirectory(prefix="fk-raw-",dir=a.stage_root or a.work) as tmp:
        L1,wire=prepare(a,v,Path(tmp))
        bound,den,routes=coefficient_bound(a.route,L1,a.curvature,a.literal)
        wire_args=[a.binary,a.tables,a.route,wire,a.work]
        if a.first_field_only:wire_args.append("first-field")
        elif a.literal:wire_args.append("literal")
        elif a.curvature=="rarita":wire_args.append("ordered")
        with f.open("x") as out:
            subprocess.run(wire_args,check=True,stdout=out)
    rs=list(map(json.loads,f.read_text().splitlines()))
    primes=P[:1] if a.first_field_only else P
    assert [r["prime"] for r in rs]==primes
    for r in rs:
        assert not r["errors"] and r["routes"]==routes
        assert r["kind"]==("literal-null-output" if a.literal else "ordinary-null-scalar-residual")
    counts=[sum(r["all_nonzero_rows_by_PBW_degree_0_32"]) for r in rs]
    certificate={
        "schema":("11d-ordinary-null-single-field-rank-screen-v1" if a.first_field_only
                  else "11d-ordinary-null-exact-curvature-combination-replay-v2"),
        "curvature":a.curvature,
        "evaluation":"literal" if a.literal else "scalar-gauge-residual",
        "primes_measured":primes,
        "combination":v,"free_column":a.free_column,"primorial":str(prod(P)),
        "integer_coefficient_bound":str(bound),"common_denominator":den,"input_l1_bound":str(L1),
        "counts_by_prime":dict(zip(primes,counts)),
        "source_counts_by_prime":{r["prime"]:r["source_p0_squared_terms"] for r in rs},
        "exact_zero_null_source":None if a.first_field_only else L1<prod(P) and not any(r["source_p0_squared_terms"] for r in rs),
        "characteristic_zero_identity":None if a.first_field_only else not any(counts),
        "cards_and_plan_hashes":{p.name:sha(p) for p in (a.candidates,a.route,a.tables,a.schedule,f,a.binary,wire)},
        "scope":("Only a one-field rank test. A modular zero is not a characteristic-zero identity." if a.first_field_only
                 else "Full uncompressed curvature row at pure null p0, before scalar-gauge subtraction."
                 if a.literal else "Full uncompressed scalar residual of the pinned curvature row at pure null p0."),
    }
    with (a.work/"sealed.json").open("x") as out:json.dump(certificate,out,indent=2,sort_keys=True);out.write("\n")
    print(a.free_column,"one-field residual rows",counts[0]) if a.first_field_only else print(
        a.free_column,"exact",not any(counts),"bound digits",len(str(bound)))


if __name__=="__main__":main()
