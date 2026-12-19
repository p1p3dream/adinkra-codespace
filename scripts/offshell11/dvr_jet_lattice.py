#!/usr/bin/env python3
"""Exact truncated-DVR image lattice core for bounded low-type blocks.

This module does not import the 11D operators.  It operates on a supplied
matrix over Q[s]/(s^precision) and keeps the image lattice distinct from
the pointwise image at s=0.  A pivot at the truncation boundary is invisible,
so callers must independently bound all possible invariant valuations.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Iterable


@dataclass(frozen=True)
class Jet:
    coefficients: tuple[Fraction, ...]

    @classmethod
    def make(cls, values: Iterable[int | Fraction], precision: int) -> "Jet":
        seq = tuple(Fraction(x) for x in values)
        if len(seq) > precision:
            raise ValueError("coefficient list exceeds precision")
        return cls(seq + (Fraction(0),) * (precision - len(seq)))

    @property
    def precision(self) -> int:
        return len(self.coefficients)

    @property
    def valuation(self) -> int:
        return next((i for i, x in enumerate(self.coefficients) if x), self.precision)

    def _check(self, other: "Jet") -> None:
        if self.precision != other.precision:
            raise ValueError("jet precisions differ")

    def __add__(self, other: "Jet") -> "Jet":
        self._check(other)
        return Jet(tuple(a + b for a, b in zip(self.coefficients, other.coefficients)))

    def __neg__(self) -> "Jet":
        return Jet(tuple(-a for a in self.coefficients))

    def __sub__(self, other: "Jet") -> "Jet":
        return self + -other

    def __mul__(self, other: "Jet") -> "Jet":
        self._check(other)
        n = self.precision
        return Jet(tuple(sum((self.coefficients[j] * other.coefficients[i - j]
                              for j in range(i + 1)), Fraction(0)) for i in range(n)))

    def shifted(self, amount: int) -> "Jet":
        if amount < 0:
            raise ValueError("negative shift")
        n = self.precision
        return Jet((Fraction(0),) * min(amount, n) + self.coefficients[:max(0, n - amount)])

    def divided_by_s(self, amount: int) -> "Jet":
        if amount < 0 or any(self.coefficients[:amount]):
            raise ValueError("jet is not divisible by requested power")
        n = self.precision
        return Jet(self.coefficients[amount:] + (Fraction(0),) * min(amount, n))

    def inverse_unit(self) -> "Jet":
        if not self.coefficients[0]:
            raise ValueError("jet is not a unit")
        out = [1 / self.coefficients[0]]
        for i in range(1, self.precision):
            out.append(-sum((self.coefficients[j] * out[i - j]
                             for j in range(1, i + 1)), Fraction(0)) / self.coefficients[0])
        return Jet(tuple(out))


def zero(n: int) -> Jet:
    return Jet.make((), n)


def one(n: int) -> Jet:
    return Jet.make((1,), n)


def identity(size: int, precision: int) -> list[list[Jet]]:
    return [[one(precision) if i == j else zero(precision) for j in range(size)]
            for i in range(size)]


def multiply(a: list[list[Jet]], b: list[list[Jet]]) -> list[list[Jet]]:
    if not a or not b or len(a[0]) != len(b):
        raise ValueError("incompatible matrix dimensions")
    n = a[0][0].precision
    if any(x.precision != n for row in a + b for x in row):
        raise ValueError("matrix precision mismatch")
    return [[sum_jets((a[i][k] * b[k][j] for k in range(len(b))), n)
             for j in range(len(b[0]))] for i in range(len(a))]


def sum_jets(values: Iterable[Jet], precision: int) -> Jet:
    result = zero(precision)
    for value in values:
        result = result + value
    return result


@dataclass
class ImageLattice:
    valuations_below_precision: tuple[int, ...]
    basis: list[list[Jet]]
    diagonal: list[list[Jet]]
    precision: int

    @property
    def visible_rank(self) -> int:
        return len(self.valuations_below_precision)

    @property
    def pointwise_image_rank(self) -> int:
        return sum(v == 0 for v in self.valuations_below_precision)


def image_lattice(matrix: list[list[Jet]]) -> ImageLattice:
    """Diagonalize by unimodular operations over truncated Q[[s]].

    The returned basis columns generate the visible image.  It is exact
    modulo s^precision, but visible rank need not equal generic rank.
    """
    if not matrix or not matrix[0] or any(len(row) != len(matrix[0]) for row in matrix):
        raise ValueError("matrix must be nonempty and rectangular")
    rows, cols = len(matrix), len(matrix[0])
    n = matrix[0][0].precision
    if not n or any(x.precision != n for row in matrix for x in row):
        raise ValueError("invalid precision")
    a = [row.copy() for row in matrix]
    left_inverse = identity(rows, n)
    vals: list[int] = []
    for k in range(min(rows, cols)):
        candidates = [(a[i][j].valuation, i, j)
                      for i in range(k, rows) for j in range(k, cols)
                      if a[i][j].valuation < n]
        if not candidates:
            break
        v, pi, pj = min(candidates)
        if pi != k:
            a[k], a[pi] = a[pi], a[k]
            for row in left_inverse:
                row[k], row[pi] = row[pi], row[k]
        if pj != k:
            for row in a:
                row[k], row[pj] = row[pj], row[k]
        unit = a[k][k].divided_by_s(v)
        inverse = unit.inverse_unit()
        a[k] = [inverse * x for x in a[k]]
        for row in left_inverse:
            row[k] = row[k] * unit
        pivot = one(n).shifted(v)
        if a[k][k] != pivot:
            raise AssertionError("pivot normalization failed")
        for i in range(k + 1, rows):
            if a[i][k].valuation == n:
                continue
            factor = a[i][k].divided_by_s(v)
            a[i] = [x - factor * y for x, y in zip(a[i], a[k])]
            for row in left_inverse:
                row[k] = row[k] + factor * row[i]
        for j in range(k + 1, cols):
            if a[k][j].valuation == n:
                continue
            factor = a[k][j].divided_by_s(v)
            for row in a:
                row[j] = row[j] - factor * row[k]
        vals.append(v)
    for i, row in enumerate(a):
        for j, x in enumerate(row):
            want = one(n).shifted(vals[i]) if i == j and i < len(vals) else zero(n)
            if x != want:
                raise AssertionError("non-diagonal Smith remainder")
    basis = [[left_inverse[i][j].shifted(vals[j]) for j in range(len(vals))]
             for i in range(rows)]
    return ImageLattice(tuple(vals), basis, a, n)


def scalar_readout_on_kernel_valuation(
    constraint: list[list[Jet]], readout: list[Jet],
    generic_constraint_rank: int,
) -> int:
    """Valuation of readout(ker constraint) without constructing the kernel.

    The generic augmented rank must be one greater than the supplied
    constraint rank.  The precision must expose every generic pivot in both
    matrices; otherwise the result would not be certified and this raises.
    For an r-row-rank constraint A and scalar row b, the ideal b(ker A) has
    valuation v(Delta_(r+1)([A;b])) - v(Delta_r(A)), where Delta denotes the
    maximal-minor ideal over the DVR.
    """
    if not constraint or not constraint[0]:
        raise ValueError("constraint matrix must be nonempty")
    cols = len(constraint[0])
    if len(readout) != cols:
        raise ValueError("readout width mismatch")
    if not 0 <= generic_constraint_rank < min(len(constraint) + 1, cols):
        raise ValueError("invalid generic constraint rank")
    base = image_lattice(constraint)
    augmented = image_lattice(constraint + [readout])
    if (base.visible_rank != generic_constraint_rank or
            augmented.visible_rank != generic_constraint_rank + 1):
        raise ValueError("generic ranks not visible at this precision")
    value = (sum(augmented.valuations_below_precision) -
             sum(base.valuations_below_precision))
    if value < 0:
        raise AssertionError("kernel readout ideal has negative valuation")
    return value
