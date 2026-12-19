#!/usr/bin/env python3
"""Exact bounded checks for the intrinsic-image lattice core."""

import unittest

from dvr_jet_lattice import (Jet, image_lattice, multiply,
                             scalar_readout_on_kernel_valuation)


class JetLatticeTests(unittest.TestCase):
    def j(self, *values):
        return Jet.make(values, 5)

    def test_unit_inverse(self):
        self.assertEqual((self.j(2, 3, 1) * self.j(2, 3, 1).inverse_unit()).coefficients,
                         self.j(1).coefficients)

    def test_intrinsic_not_pointwise(self):
        s, one, z = self.j(0, 1), self.j(1), self.j()
        result = image_lattice([[s, z], [z, one]])
        self.assertEqual(result.valuations_below_precision, (0, 1))
        self.assertEqual(result.visible_rank, 2)
        self.assertEqual(result.pointwise_image_rank, 1)
        self.assertEqual(result.basis, [[z, s], [one, z]])

    def test_row_column_operations_preserve_image(self):
        s, one, z = self.j(0, 1), self.j(1), self.j()
        matrix = [[s + s * s, one + s], [self.j(0, 0, 2), s]]
        result = image_lattice(matrix)
        self.assertEqual(result.valuations_below_precision, (0, 2))
        self.assertEqual(result.visible_rank, 2)
        self.assertEqual(result.pointwise_image_rank, 1)
        self.assertEqual(len(multiply(result.basis, [[one, z], [z, one]])), 2)

    def test_boundary_rank_is_not_generic_rank(self):
        result = image_lattice([[self.j()]])
        self.assertEqual(result.visible_rank, 0)
        self.assertEqual(result.pointwise_image_rank, 0)

    def test_scalar_readout_on_kernel_valuation(self):
        s, one, z = self.j(0, 1), self.j(1), self.j()
        self.assertEqual(scalar_readout_on_kernel_valuation(
            [[s, z]], [z, s * s * s], 1), 3)
        self.assertEqual(scalar_readout_on_kernel_valuation(
            [[s, one, z]], [z, z, s * s], 1), 2)
        self.assertEqual(scalar_readout_on_kernel_valuation(
            [[one, z, z], [z, s * s, z]], [z, z, s], 2), 1)
        self.assertEqual(scalar_readout_on_kernel_valuation(
            [[s, one, z], [z, s * s, one]], [z, z, one], 2), 3)

    def test_scalar_readout_requires_visible_augmented_rank(self):
        s, z = self.j(0, 1), self.j()
        with self.assertRaises(ValueError):
            scalar_readout_on_kernel_valuation([[s, z]], [z, z], 1)
        with self.assertRaises(ValueError):
            scalar_readout_on_kernel_valuation([[s, z]], [z, s.shifted(4)], 1)


if __name__ == "__main__":
    unittest.main()
