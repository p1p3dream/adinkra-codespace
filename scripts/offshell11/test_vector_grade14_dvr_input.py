#!/usr/bin/env python3

import unittest
from fractions import Fraction

from vector_grade14_dvr_input import FRAME, load_physical_symbols, load_symbols


class InputTests(unittest.TestCase):
    def test_explicit_parameter_join_and_payloads(self):
        with self.assertRaises(ValueError):
            load_symbols()
        columns = load_symbols(physical_s_per_t=Fraction(2))
        self.assertEqual(len(columns), 11)
        self.assertTrue(all(columns))
        self.assertEqual(sum(bool(c.coefficients[0]) for c in columns[0].values()), 198)
        self.assertEqual(sum(bool(c.coefficients[3]) for c in columns[1].values()), 198)
        # A coefficient of t^j becomes 2^-j times that of s^j.
        raw = load_symbols(physical_s_per_t=Fraction(1))
        for vector in (0, 1, 10):
            for mask in columns[vector]:
                self.assertEqual(columns[vector][mask].coefficients,
                                 tuple(raw[vector][mask].coefficients[j] / 2 ** j
                                       for j in range(4)))

    def test_sealed_physical_signed_permutation(self):
        import json
        frame = json.loads(FRAME.read_text())
        source = load_symbols(physical_s_per_t=Fraction(-1))
        physical = load_physical_symbols()
        self.assertEqual(len(physical), 11)
        for chevalley_index, physical_index in enumerate(frame["physical_index_for_chevalley"]):
            sign = frame["physical_sign_for_chevalley"][chevalley_index]
            self.assertEqual(physical[physical_index],
                             {mask: value if sign == 1 else -value
                              for mask, value in source[chevalley_index].items()})
        self.assertEqual(sum(bool(x.coefficients[0]) for x in physical[1].values()), 198)


if __name__ == "__main__":
    unittest.main()
