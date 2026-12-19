"""Consume the sealed charge stage exactly once. Standard library only."""
from itertools import product
from math import comb, factorial
from pathlib import Path
from runpy import run_path

root = Path(__file__).resolve().parent
prev = run_path(str(root / 'paircharge-handoff.py'))
check, digest, verify = (prev[name] for name in ('check', 'digest', 'verify'))
inputs = root / 'pairscreen-v2-input.sha256'
ticket = root / 'pairscreen-v2-started.txt'
out = root / 'ten_pairscreen.log'
seal = root / 'pairscreen-v2-output.sha256'


def sources():
    verify(inputs)
    verify(root / 'paircharge-output.sha256')
    prev['verify_inputs']()


def plus(a, b, scale=1):
    ans = dict(a)
    for i, c in b.items():
        ans[i] = ans.get(i, 0) + scale*c
    return {i:c for i,c in ans.items() if c}


def wedge(a, b):
    ans = {}
    for i, x in a.items():
        for j, y in b.items():
            if not i & j:
                swaps = sum((j & ((1<<k)-1)).bit_count() for k in range(11) if i & (1<<k))
                ans[i|j] = ans.get(i|j, 0) + (-1)**swaps*x*y
    return {i:c for i,c in ans.items() if c}


def power(x, n):
    ans = {0:1}
    for _ in range(n):
        ans = wedge(ans, x)
    return ans


def contract(x):  # l = first coordinate
    return {i-1:c for i,c in x.items() if i & 1}


def run():
    v = [{1<<i:1} for i in range(11)]
    for i in range(11):
        for j in range(11):
            expected = {} if i == j else {(1<<i)|(1<<j):1 if i < j else -1}
            check(wedge(v[i], v[j]) == expected, 'ascending exterior order')
    p = plus(v[0], v[1], 2)
    z = wedge(v[0], v[3])
    for i in range(1, 11, 2):
        z = plus(z, wedge(v[i], v[i+1]))
    f = contract(wedge(p, z))
    long = wedge(p, contract(z))
    check(z == plus(f, long) and not wedge(long, long), 'exterior split')
    leading = power(f, 5)
    mixed = wedge(power(f, 4), long)
    check(leading and mixed and not contract(f), 'nonzero terms')
    check(power(z, 5) == plus(leading, mixed, 5), 'exterior fifth power')
    check(power(z, 5) != plus(leading, mixed), 'lost factor undetected')
    check(leading == {(1<<11)-2:factorial(5)}, 'orientation')
    # e = v0, dual v1. Screen v2..v10. Also test a nonadapted covector.
    screen = [wedge(v[i], v[j]) for i in range(2,11) for j in range(i+1,11)]
    null = [wedge(v[0], v[i]) for i in range(2, 11)]
    for i, obj in enumerate(null+screen):
        lifted = wedge(v[0], obj)
        tilted = {m-4: (-1)**((m & 3).bit_count())*c for m,c in lifted.items() if m & 4}
        actual = plus(contract(lifted), tilted, 3)
        target = {} if i < 9 else obj
        check({m:c for m,c in actual.items() if not m & 3} == target, 'screen')
        check(i >= 9 or not actual, 'longitudinal contamination')
    parts = [x for x in product(range(2,8), repeat=5) if sum(x) <= 15]
    check(len(parts) == comb(10,5) and max(map(max, parts)) == 7, 'new degree bounds')
    b = comb(10,2)*sum(comb(10+i,10) for i in range(6))
    slots = [comb(10+i,10)-comb(8+i,10) for i in range(2,8)]
    budget = sum(i*x for i,x in enumerate(slots,1))
    check((b,budget) == (196560,147993), 'screen constants')
    return (f'fifth power F^5 {leading} F^4 L {mixed} mutation rejected\n'
            f'screen {len(screen)} retained longitudinal {len(null)} killed\n'
            f'ordered degrees {len(parts)} max shift {max(map(sum,parts))} radial matrices {b}\n'
            f'slots {slots} weighted sum {budget}\n'
            f'screen rank denominator against dim P E {len(screen)*budget*sum(b**i for i in range(4))}\n')


if __name__ == '__main__':
    sources()
    if seal.exists():
        verify(seal)
        print('Already handed off. Verified only.')
    else:
        check(not ticket.exists() and not out.exists(), 'partial stage')
        with ticket.open('x') as f:
            f.write(digest(inputs)+'  '+inputs.name+'\n')
        result = run()
        sources()
        with out.open('x') as f:
            f.write(result)
        with seal.open('x') as f:
            for path in (inputs, ticket, out):
                f.write(digest(path)+'  '+path.name+'\n')
        verify(seal)
        print(result, end='')
