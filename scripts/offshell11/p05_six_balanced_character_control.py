"""A 600|600 little-group character control, not an action on the saved auxiliaries."""
from collections import Counter
from p05_six_gravitino_aux_floor import one, v, twoform, spin, mult, tensor, dim


def main():
    mid = Counter({(3, 2): 1, (2, 3): 1})
    high = Counter({(4, 1): 1, (1, 4): 1})
    s16, s20 = spin + mid, mid + high
    active = mult(13, spin) + mult(8, s16) + mult(4, s20)
    old_f = mult(2, tensor(v, spin)) + mult(12, spin)
    old_b = mult(8, one) + mult(6, v) + mult(2, twoform)
    fermions = old_f + mult(2, active)
    A = mult(15, one) + mult(9, v) + mult(4, twoform)
    assert dim(A) == 75 and tensor(mult(2, spin), A) == fermions
    bosons = tensor(mult(4, one) + v, A)
    assert dim(bosons) == dim(fermions) == 600 and not (old_b - bosons)
    assert bosons[(1, 1)] == 69
    print('odd target fits A=15 singlets + 9 vectors + 4 two-forms; '
          'even target contains all old bosons and has 69 singlets')


if __name__ == '__main__':
    main()
