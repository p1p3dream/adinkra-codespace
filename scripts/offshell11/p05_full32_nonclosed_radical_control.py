"""Word-level exact checks for a nonclosed two-radical image in a bounded local model."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json


def act(j, x, d, delta):
    out = {}
    def add(key, value):
        out[key] = out.get(key, F(0)) + value
    bit = 1 << j
    for (g,slot,e), c in x.items():
        # g indexes a word in the regular Cl_n, e a word in exterior degree.
        sign_g = (-1)**((g & (bit-1)).bit_count())
        add((g^bit, 1-slot, e), c*sign_g*(delta if slot else 1))
        if e & bit:
            sign_e = (-1)**((e & (bit-1)).bit_count()+g.bit_count())
            add((g,slot,e^bit), c*d*sign_e)
    return {k:v for k,v in out.items() if v}


def build():
    P=Path(__file__).resolve().parents[2]/'docs/11d-offshell-work/P05'
    raw=(P/'p05_full32_fredholm_word_crossing-20261203.md').read_bytes()
    digest=sha256(raw).hexdigest()
    assert digest=='8aa34189d535723da6f5cfc59063f9842f0f10abcdeff89e34b20a902e85c20a'
    checks=0
    n=3
    # Each entry of the bracket is of degree <=2 in either parameter.
    # Three rational values per parameter certify the small alphabet polynomially.
    for delta in [F(-1),F(0),F(2)]:
        for d in [F(0),F(1,2),F(1)]:
            for g in range(1<<n):
                for slot in (0,1):
                    for e in range(1<<n):
                        k=(g,slot,e); x={k:F(1)}
                        for i in range(n):
                            for j in range(i,n):
                                M=act(i,act(j,x,d,delta),d,delta)
                                for a,v in act(j,act(i,x,d,delta),d,delta).items():
                                    M[a]=M.get(a,F(0))+v
                                assert {a:v for a,v in M.items() if v}==({k:2*delta} if i==j and delta else {})
                                checks+=1
    # Check every coordinate two-word lift in the full 16-label formulas.
    # Ascending exterior representative is e_i wedge e_j; iota_i iota_j gives -1.
    pairs=0
    for i in range(16):
        for j in range(i+1,16):
            d=F(1,7)
            x={(0,1,(1<<i)|(1<<j)):-1/d}
            assert act(i,act(j,x,d,0),d,0)=={(0,1,0):d}
            pairs+=1
    return dict(crossing_note_sha256=digest,small_exact_bracket_cells=checks,
                full_label_two_word_prelifts=pairs,slot_weight="1/n for n >= 1",
                boundary_vector="d_n times (1_Cl,lower r-slot,exterior vacuum)",
                lower_bound_on_full_preimage_slot_norm="1/(2+d_n)",
                scope="Fixed normal trait; real compact-covariant bounded strict charge model and approximate image witness. No Ward kinetic, physical source, full Lorentz extension or off-shell irreducibility proved.")

if __name__=='__main__':print(json.dumps(build(),indent=2))
