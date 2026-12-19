"""Degree-zero square on the active slot, with second-factor-only corrections."""
from p05_doublet_form_only_gram_relaxation import old
from p05_doublet_gauge_spin32 import eye


def main():
    f, b, k = old()
    t0 = -k * (4 * eye(80) - f[0] * b[0])
    # First actual form input, in carrier slot 1, for the square of charge 0.
    v = f[1][:, 12]
    residual = -(v.conjugate().T * t0 * v)[0].expand()
    assert residual == -24
    print(residual)


if __name__ == '__main__':
    main()
