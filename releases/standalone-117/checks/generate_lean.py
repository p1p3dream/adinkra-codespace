"""Produce kernel-checkable integer equations from the pinned rational certificate."""
from pathlib import Path
import gzip, hashlib, io, json, tarfile, sys
from fractions import Fraction as Q
from math import lcm

ROOT = Path(__file__).resolve().parents[1]
archive = (ROOT/'evidence/pinned-certificate.tar.gz').read_bytes()
if hashlib.sha256(archive).hexdigest() != 'a1aaca4d6aa10ded43b91defa7cf41d15c1452198572dfa43e122e7bee8bcf3f':
    raise ValueError('wrong input archive')
with tarfile.open(fileobj=io.BytesIO(archive), mode='r:gz') as t:
    def read(n):
        b = t.extractfile(n).read()
        return json.loads(gzip.decompress(b) if n.endswith('.gz') else b)
    m = read('matrix.json.gz')
    c = read('117-explicit-copy.json')
    h = read('order0.json')
    w = read('actual-wave-in-frame.json.gz')
ids = list(map(tuple, m['ids']))
low = [ids.index(tuple(i)) for i in h['ids']]
def coords(entries):
    a = {tuple(i):Q(x) for i,x in entries}
    assert len(a) == len(entries) and a.keys() <= set(ids)
    return [a.get(i,Q(0)) for i in ids]
z = coords(c['single117'])
wave = coords(w['frame_coefficients_at_native_grade3'])
D = lcm(*(q.denominator for q in z + wave))
assert D > 0 and len(set(ids)) == len(m['T']) == 140 and len(low) == 17
text = ['-- Generated from the pinned certificate by checks/generate_lean.py.',
        '-- Integer coordinates use a common positive denominator; each row has its own positive scale.',
        'import Std', 'namespace Standalone117', 'set_option maxRecDepth 8192',
        'set_option maxHeartbeats 2000000', f'def scale : Int := {D}',
        'theorem scale_pos : 0 < scale := by decide']
def define(prefix, xs):
    for j,q in enumerate(xs):
        text.append(f'def {prefix}{j:03d} : Int := {int(D*q)}')
define('z',z); define('w',wave)
def row(hh, ix, prefix):
    v=list(map(Q,hh))
    assert len(v)==len(ix)
    den=lcm(*(q.denominator for q in v))
    terms=[f'({int(den*q)} : Int) * {prefix}{j:03d}' for j,q in zip(ix,v) if q]
    return ' + '.join(terms) or '(0 : Int)',den
names=[]
def th(name,lhs,rhs):
    text.append(f'def {name}Claim : Prop := ({lhs}) = ({rhs})')
    text.append(f'theorem {name} : {name}Claim := by unfold {name}Claim; decide')
    names.append(name)
for i,a in enumerate(m['T']):
    v,k=row(a,range(140),'z')
    th(f'eigen{i:03d}',v,f'({32*k} : Int) * z{i:03d}')
for i,a in enumerate(h['Z0_rows']):
    v,k=row(a,low,'z'); b,k2=row(a,low,'w');assert k2==k
    th(f'lattice{i:02d}',v,b)
assert len(h['Z0_rows'])==15
b,_=row(h['Z1_on_first_three'],low[:3],'z');th('pole',b,'(0 : Int)')
j=next(i for i,q in enumerate(z) if q)
text+= [f'theorem nonzeroWitness : z{j:03d} ≠ 0 := by decide',
        'theorem certificate : '+' ∧ '.join(n+'Claim' for n in names)+' :=',
        '  ⟨'+', '.join(names)+'⟩', '#print axioms certificate','end Standalone117','']
out='\n'.join(text)
target=ROOT/'lean/Certificate.lean'
if sys.argv[1:]==['--write']:target.write_text(out)
elif sys.argv[1:] or target.read_text()!=out:raise SystemExit('regeneration mismatch or invalid option')
else:print('Generated Lean propositions match the archived rational input.')
