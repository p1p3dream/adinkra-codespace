#!/usr/bin/env python3
"""Stage exact device replays of candidate curvatures on certified local K.

Retains the sealed legacy contraction, PBW and Gram code, but replaces its
hard-coded relative gauge trial by the actual canonical Eq. (25) gauge
basis surviving Riemann and both hooks. The replays are bounded output
components until Lorentz transport in this convention is verified.
"""
import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import struct

from seal_vector_hook_fourform_gate import packed_gamma
from weight2_gravitino_templates import generate as gen2
from weight5_fourform_templates import generate as gen5
from weight5_fourform_templates import patterns as form_patterns, template as form_template

ROOT = Path(__file__).resolve().parents[2]
S, V, H = 32, 11, 10240


def digest(data):
    return hashlib.sha256(data).hexdigest()


def raw_certified_gauge(path):
    literal = struct.unpack("384b", packed_gamma())

    def act(a, x):
        return (1 if x > 0 else -1) * literal[a*S+abs(x)-1]

    data = path.read_bytes()
    states = json.loads(data)
    assert states["schema"] == "11d-first-local-literal-hook-sample-rational-kernel-v1"
    assert states["gradient_rank_lower_bound"] == V
    raw = [[None for _ in range(V*S)] for _ in range(V)]
    for lane, records in enumerate(states["kernel_vectors_in_declared_registers"]):
        coefficient = {}
        for h, a, b in records:
            x = Fraction(int(a), int(b))
            if h < H:
                hs, d = divmod(h,S)
                v, s = divmod(hs,S)
                v += 1
                et = -act(0,act(v,s+1))
                for target, value in ((v*S+s,x),(abs(et)-1,x*(1 if et>0 else -1))):
                    key = (target,d)
                    coefficient[key] = coefficient.get(key,0)+value
            elif h < H + 507:
                assert h == H + 496 + lane and x == Fraction(-1,9)
            else:
                assert h == H + 507 + lane and x == 1
        trace = {}
        for (target,d), val in coefficient.items():
            if not val:
                continue
            assert raw[lane][target] is None
            v,s = divmod(target,S)
            n = val * 9
            assert n.denominator == 1 and 1 <= abs(n) <= 11
            raw[lane][target] = (d,int(n))
            t = (-1 if v == 0 else 1)*act(v,s+1)
            label = (abs(t)-1,d)
            trace[label]=trace.get(label,0)+(1 if t>0 else -1)*val
        assert not any(trace.values()), "lift escaped the original gamma trace"
    assert all(all(x is not None for x in table) for table in raw)
    for b in range(V):
        eta = -1 if b == 0 else 1
        for v in range(V):
            for s in range(S):
                entry = eta * act(b, act(v, s+1))
                assert raw[b][v*S+s] == (
                    abs(entry)-1, (1 if entry > 0 else -1)-9*eta*(v == b))
    # These are the adjoint spin generators of the time-fixed rotation
    # group.  C and Gamma_0 remain invariant on this subgroup.
    for i in range(1,V):
        for j in range(i+1,V):
            for s in range(S):
                rot = act(i,act(j,s+1))
                for fixed in [0,V]:
                    assert act(i,act(j,act(fixed,s+1))) == act(fixed,rot)
                for a in range(1,V):
                    lhs = act(i,act(j,act(a,s+1)))
                    rhs = act(a,rot)
                    assert lhs == (-rhs if a in (i,j) else rhs)
    scale = 9
    packed = b"".join(struct.pack("bb",*cell) for table in raw for cell in table)
    return data, packed, scale


def replace_once(text, old, new):
    assert text.count(old) == 1, repr(old)
    return text.replace(old,new)


def bind_common(text, case, legacy_check):
    text=replace_once(text,case,case+"""
struct LiftInput { int8_t derivative, numerator; };
static_assert(sizeof(LiftInput)==2);
__constant__ LiftInput certified_lift[N*N*S];
""")
    return replace_once(text,legacy_check,"""
  std::array<LiftInput,N*N*S> lifts{};
  if(!"""+("f" if "f.peek" in legacy_check else "in")+""".read((char*)lifts.data(),sizeof(lifts))) return 19;
  for(const auto& cell:lifts)
    if(cell.derivative<0 || cell.derivative>=S || !cell.numerator || abs(cell.numerator)>11) return 20;
  CUDA(cudaMemcpyToSymbol(certified_lift,lifts.data(),sizeof(lifts)));
  """+legacy_check.strip())


def gravitino(text):
    text=bind_common(text,"__constant__ Case cases[C];",
                     "  if(f.peek()!=EOF)return 4;")
    start=text.index("  if(g.kind==2){store(out,1u<<s")
    stop=text.index("\n}",start)
    return text[:start]+"""  if(g.kind==2){store(out,1u<<s,1-a,b,-val);return;}
  const auto gk=certified_lift[(b*N+t.v)*S+s];
  if(g.kind==1){
    store(out,1u<<gk.derivative,1-a,t.p,gk.numerator*val);
    return;
  }
  int e=((id/N)>>5)&31,d=word[t.k*S+e],ds[2]={idx(d),e};
  expand<2>(lower,out,1u<<gk.derivative,1-a,-1,gk.numerator*val*sgn(d),ds);"""+text[stop:]


def fourform(text):
    text=bind_common(text,"__constant__ Case cases[C];",
                     "  if(in.peek()!=EOF || cs.back().start[4]!=sizes[1]) return 3;")
    start=text.index("  if(g.kind==2){\n    int d=word[t.k")
    stop=text.index("\n}",start)
    return text[:start]+"""  if(g.kind==2){
    int d=word[t.k*S+s], deriv[2]={ix(d),s};
    // The existing scalar column includes the factor 11*i/2.
    expand<2>(lower,out,b,0,pushp(p,b),-11*value*sg(d),deriv);
    return;
  }
  int f=word[t.l*S+s];
  const auto gk=certified_lift[(b*N+t.v)*S+s];
  value*=sg(f);
  if(g.kind==0){
    int d=word[t.k*S+e], deriv[3]={ix(d),e,ix(f)};
    expand<3>(lower,out,b,1u<<gk.derivative,p,gk.numerator*value*sg(d),deriv);
  } else {
    int deriv[1]={ix(f)};
    expand<1>(lower,out,b,1u<<gk.derivative,pushp(p,t.p),gk.numerator*value,deriv);
  }"""+text[stop:]


def spatial_fourform(text):
    text = fourform(text)
    text = replace_once(text, "int p=0xff0|omit;", "int p=0xff0|(omit+1);")
    return replace_once(text, "r=a*35960+form_rank(spin);", "r=(a-1)*35960+form_rank(spin);")


def gen5_spatial(path):
    """Same eight candidates, with target axes 1,2,3,4 rather than 0,1,2,3."""
    cases, records = [], []
    for kind in (0,1,2):
        for k,l,edges in (form_patterns(kind) if kind != 2 else [(3,0,())]):
            offsets = [len(records)]
            for omit in range(4):
                out = tuple(v+1 for v in range(4) if v != omit)
                if kind == 2:
                    records.append((sum(1<<a for a in out),0,11,11,1))
                else:
                    records.extend(form_template(out,kind,edges))
                offsets.append(len(records))
            cases.append((kind,*offsets))
    assert len(cases) == 57
    blob = struct.pack("<2i",len(cases),len(records)) + packed_gamma()
    blob += b"".join(struct.pack("<6i",*c) for c in cases)
    blob += b"".join(struct.pack("<5i",*r) for r in records)
    path.write_bytes(blob)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("lift",type=Path)
    parser.add_argument("output",type=Path)
    a=parser.parse_args()
    a.output.mkdir(exist_ok=True,parents=True)
    data, raw, scale=raw_certified_gauge(a.lift)
    out={"scope":"literal gravitino 01 and four-form charts 0123 and 1234, with the certified first local K",
         "exact_lift_sha256":digest(data),"full_raw_gamma_trace":0,
         "lift_scale":scale,"gauge_payload_sha256":digest(raw),
         "scale_superfield_shift_after_common_scaling":"-p_b"}
    for name, base, transform, generate, pinned, columns in [
        ("weight2_gravitino","weight2_gravitino",gravitino,gen2,
         "739335894882478ff4077cefb3e397e6b1ad33d6e93c54a1a387f6420d94fd59",
         [0,2,4,5,7,9,10,27,28,30]),
        ("weight5_fourform","weight5_fourform",fourform,gen5,
         "ebae3d75efe4a7d0636b203453c23929b48d540d419a3d9ba68e448c9d69768d",
         [0,3,4,6,51,53,54,56]),
        ("weight5_spatial_fourform","weight5_fourform",spatial_fourform,gen5_spatial,
         "ebae3d75efe4a7d0636b203453c23929b48d540d419a3d9ba68e448c9d69768d",
         [0,3,4,6,51,53,54,56]),
    ]:
        src=(ROOT/"cuda"/f"fk_{base}_v1.cu").read_bytes()
        assert digest(src)==pinned
        out_src=transform(src.decode()).encode()
        (a.output/f"{name}.cu").write_bytes(out_src)
        dat=a.output/f"{name}.bin"
        generate(dat)
        combined=dat.read_bytes()+raw
        dat.write_bytes(combined)
        out[name]={"columns":columns,"legacy_source_sha256":pinned,
                   "derived_source_sha256":digest(out_src),"full_input_sha256":digest(combined)}
    (a.output/"run-spec.json").write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    main()
