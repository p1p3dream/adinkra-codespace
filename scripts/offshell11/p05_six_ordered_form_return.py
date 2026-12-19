"""One necessary dual-slot entry for the ordered Euler-carrier return, at e0."""
from p05_doublet_form_only_gram_relaxation import old
from p05_doublet_gauge_spin32 import eye


def main():
    f, b, k = old()
    # The quotient basis orders the 12 metric inputs before the form inputs.
    r0 = 4 * eye(80) - f[0] * b[0]
    cell = (f[1][:, 12].conjugate().T * k * r0[:, 5])[0].expand()
    assert cell == -8
    print(cell)


if __name__ == '__main__':
    main()
