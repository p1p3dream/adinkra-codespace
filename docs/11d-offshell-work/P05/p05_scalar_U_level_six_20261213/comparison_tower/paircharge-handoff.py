"""One-way, local receipt transition. Never starts a search or a worker."""
from hashlib import sha256
from itertools import combinations, product
from math import comb
from pathlib import Path

root = Path(__file__).resolve().parent
inputs = root / 'paircharge-input.sha256'
out = root / 'ten_paircharge.log'
seal = root / 'paircharge-output.sha256'
ticket = root / 'paircharge-started.txt'


def check(flag, what):
    if not flag:
        raise SystemExit('Inspect without repeating: ' + str(what))


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def verify(path):
    for line in path.read_text().splitlines():
        h, name = line.split('  ', 1)
        check(digest(root / name) == h, name)


def verify_inputs():
    for path in (inputs, root / 'pairprice-output.sha256', root / 'pairprice-input.sha256'):
        verify(path)


def run():
    # Only new finite controls. Five positive degrees summing to 5..10.
    parts = [p for p in product(range(1, 11), repeat=5) if sum(p) <= 10]
    check(len(parts) == comb(10, 5), 'composition count')
    radius = max(sum(j+1 for j in p) for p in parts)
    depth = max(max(p) for p in parts)
    check((radius, depth) == (15, 6), 'coefficient shift')
    # A marked digit 1 chooses the radial term. Count only possible products.
    masks = [mask for mask in product((0, 1), repeat=5) if sum(mask) < 4]
    prefixes = [mask.index(0) for p in parts for mask in masks
                if all(j > k for j, k in zip(p, mask))]
    check(set(prefixes) == set(range(4)), 'left words')
    b = comb(11, 2)*sum(comb(10+j, 10) for j in range(depth-1))
    cost = sum(b**i for i in set(prefixes))
    tests = [comb(10+j, 10)-comb(8+j, 10) for j in range(1, depth+1)]
    jet = sum(j*n for j, n in enumerate(tests, 1))
    check((b, jet) == (75075, 60333), 'jet budgets')
    # Longitudinal rows and null translates a_i + C_ij, i<j.
    # Exact determinant using integer row subtraction. Dropping the shears
    # must leave rank nine, not 45.
    pairs = list(combinations(range(9), 2))
    unit = [[int(i == j) for j in range(45)] for i in range(45)]
    for shear in (0, 1):
        rows = unit[:9] + [[x+shear*y for x, y in zip(unit[i], unit[9+k])]
                          for k, (i, j) in enumerate(pairs)]
        for k, (i, j) in enumerate(pairs):
            rows[k+9] = [x-y for x, y in zip(rows[k+9], rows[i])]
        check(rows == (unit if shear else unit[:9]+[[0]*45]*36), 'null orbit')
    return (f'positive compositions {len(parts)} max degree {depth} radius {radius}\n'
            f'prefix lengths {sorted(set(prefixes))} radial matrices {b} word bound {cost}\n'
            f'null evaluation slots {tests} weighted sum {jet}\n'
            f'shear basis rank 45 determinant 1; no-shear rank 9\n'
            f'individual rank denominator against dim P E {45*jet*cost}\n')


if __name__ == '__main__':
    verify_inputs()
    if seal.exists():
        verify(seal)
        print('Already handed off. Verified only.')
    else:
        check(not out.exists() and not ticket.exists(), 'partial stage')
        with ticket.open('x') as f:
            f.write(digest(inputs)+'  '+inputs.name+'\n')
        result = run()
        verify_inputs()
        with out.open('x') as f:
            f.write(result)
        with seal.open('x') as f:
            for path in (inputs, ticket, out):
                f.write(digest(path)+'  '+path.name+'\n')
        verify(seal)
        print(result, end='')
