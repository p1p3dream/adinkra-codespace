"""Test all nine partner Gram blocks in the common TN coordinates, before fitting J."""
import json
from p05_doublet_carrier_spin4_complement_extended16 import bind
from p05_doublet_carrier_spin4_returns import da


def main():
    sides,T,N,refs = bind()
    F = T*N
    assert F.shape == (20,6) and F.rank() == 6
    grams = []
    for side in sides:
        K = [a*F for a in side['K']]
        grams.append([[da(a)*side['Si']*b for b in K] for a in K])
    L,R = grams
    for a in range(3):
        for b in range(3):
            assert L[a][b] == R[2-a][2-b]
    print(json.dumps(dict(source=refs, domain='common TN only', checked_blocks=9,
                          block_shape=[6,6], partner_channel_order=[2,1,0]), indent=2))


if __name__ == '__main__':
    main()
