"""Filter spectator allocations by the separate signed H33 detector inequalities."""
from hashlib import sha256
from pathlib import Path
import json


def main():
    p = Path(__file__).resolve().parents[2] / 'docs/11d-offshell-work/P05'
    stem = 'p05_doublet_carrier_spin4_complement_spectator'
    raw = (p / (stem+'-20261202.json')).read_bytes()
    assert sha256(raw).hexdigest() == '46d30d23057d1e0f4713f0dd11529bba274c34d2b0e5eb71cabbddb3745229c4'
    receipt = json.loads(raw)
    raw = (p / (stem+'_allocations-20261202.json')).read_bytes()
    assert sha256(raw).hexdigest() == receipt['shared_allocation_sha256']
    data = json.loads(raw)
    assert data['type_order'] == [[1,1],[1,3],[2,2],[2,4],[3,1],[3,3],[4,2]]
    for row in data['rosters']:
        c = row['c']
        m = [21-9*c,9+3*c,19,4,9+3*c,7-c,4]
        feasible = 0
        for p in row['positive_allocations']:
            n = [a-b for a,b in zip(m,p)]
            # Actual H33 indices can be smaller than p[5], n[5].
            # Using these upper capacities gives necessary conditions only.
            if (p[0] >= 6-9*n[5] and n[0] >= 10-9*p[5]
                and all(p[i] >= 9-3*p[5] and n[i] >= 5-3*n[5] for i in (1,4))):
                feasible += 1
        assert feasible == (17136,9864,1944)[c]
        print(c, len(row['positive_allocations']), feasible)


if __name__ == '__main__':
    main()
