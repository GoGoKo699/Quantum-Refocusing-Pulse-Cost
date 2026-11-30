#!/usr/bin/env python3
"""Finite checks of the arithmetic, physical toggling, and projection bound."""

from fractions import Fraction as F
from itertools import combinations
import unittest

from refocusing import (
    _irreducible_polynomial,
    _quadratic_row,
    _walsh_row,
    compile_schedule,
)


def physical_trajectory(schedule, initial_bits, couplings, duration):
    """Apply the boundary X gates directly to a computational basis input."""
    bits = list(initial_bits)
    gates = 0
    phase = F(0)
    boundaries = dict(schedule.pulse_boundaries())
    for boundary in range(schedule.intervals + 1):
        for qubit in boundaries.get(boundary, ()):
            bits[qubit] ^= 1
            gates += 1
        if boundary < schedule.intervals:
            energy = sum(strength * (-1) ** (bits[i] ^ bits[j])
                         for (i, j), strength in couplings.items())
            phase += energy * duration / schedule.intervals
    return tuple(bits), phase, gates


def projection_loss(jumps, grid_size, shift):
    """Exact L2 loss for a cyclic step function under one shifted partition."""
    cell_length = F(1, grid_size)
    extended_jumps = jumps + tuple(t + 1 for t in jumps)
    captured = F(0)
    for cell in range(grid_size):
        start = shift + cell * cell_length
        stop = start + cell_length
        endpoints = (start,) + tuple(t for t in extended_jumps if start < t < stop) + (stop,)
        signed_time = sum(
            (right - left) * (-1) ** sum(t <= left for t in extended_jumps)
            for left, right in zip(endpoints, endpoints[1:])
        )
        captured += signed_time**2 / cell_length
    return 1 - captured


def average_projection_loss(jumps, grid_size):
    """Integrate piecewise quadratics in the shift using exact Simpson rules."""
    period = F(1, grid_size)
    breakpoints = sorted({F(0), period, *(t % period for t in jumps)})
    integral = F(0)
    for left, right in zip(breakpoints, breakpoints[1:]):
        midpoint = (left + right) / 2
        values = [projection_loss(jumps, grid_size, shift) for shift in (left, midpoint, right)]
        integral += (right - left) * (values[0] + 4 * values[1] + values[2]) / 6
    return integral / period


class Verification(unittest.TestCase):
    def test_walsh_orthogonality(self):
        for pairs in (2, 3, 5, 16, 33):
            with self.subTest(pairs=pairs):
                schedule = compile_schedule(pairs)
                self.assertEqual(schedule.method, "Walsh")
                self.assertTrue(pairs <= schedule.intervals < 2 * pairs)
                self.assertTrue(all(schedule.overlap(2 * i, 2 * j) == 0
                                    for i, j in combinations(range(pairs), 2)))

    def test_full_kerdock_gram_matrices(self):
        for degree in (1, 3, 5):
            length = 1 << (degree + 1)
            root_length = 1 << ((degree + 1) // 2)
            modulus = _irreducible_polynomial(degree)
            walsh = [_walsh_row(label, length) for label in range(length)]
            rows = [refinement ^ row
                    for a in range(1 << degree)
                    for refinement in (_quadratic_row(a, degree, modulus),)
                    for row in walsh]
            with self.subTest(length=length):
                self.assertEqual(len(set(rows)), length**2 // 2)
                self.assertTrue(all(not (row & 1) for row in rows))
                for i, row in enumerate(rows):
                    for j in range(i + 1, len(rows)):
                        overlap = abs(length - 2 * (row ^ rows[j]).bit_count())
                        expected = 0 if i // length == j // length else root_length
                        if overlap != expected:
                            self.fail(f"unexpected integer overlap {overlap} for rows {i}, {j}")

    def test_compiled_schedules_respect_resource_and_precision(self):
        for pairs, epsilon, expected in ((5, F(0), "Walsh"), (16, F(1, 4), "Walsh"),
                                         (5, F(1, 2), "real Kerdock"),
                                         (65, F(1, 4), "real Kerdock"),
                                         (257, F(1, 8), "real Kerdock")):
            with self.subTest(pairs=pairs, epsilon=epsilon):
                schedule = compile_schedule(pairs, epsilon)
                self.assertEqual(schedule.method, expected)
                self.assertLessEqual(schedule.pulse_count, 2 * pairs * schedule.intervals)
                if expected == "real Kerdock":
                    self.assertLess(schedule.intervals * epsilon**2, 8)
                    self.assertTrue(any(schedule.overlap(0, 2 * j) != 0 for j in range(1, pairs)))
                self.assertTrue(all(schedule.overlap(2 * i, 2 * i + 1) == 1
                                    for i in range(pairs)))
                self.assertTrue(all(abs(schedule.overlap(2 * i, 2 * j)) <= epsilon
                                    for i, j in combinations(range(pairs), 2)))
                pulse_counts = [0] * schedule.qubits
                for boundary, targets in schedule.pulse_boundaries():
                    self.assertTrue(1 <= boundary <= schedule.intervals)
                    self.assertEqual(len(set(targets)), len(targets))
                    for qubit in targets:
                        pulse_counts[qubit] += 1
                self.assertEqual(sum(pulse_counts), schedule.pulse_count)
                self.assertTrue(all(count % 2 == 0 for count in pulse_counts))
                self.assertEqual(pulse_counts[::2], pulse_counts[1::2])

    def test_physical_phase_for_all_basis_inputs(self):
        for epsilon in (F(0), F(1, 2)):
            schedule = compile_schedule(5, epsilon)
            duration = F(7, 6)
            couplings = {(i, j): F((3 * i - 5 * j) % 13 - 6, i + j + 2)
                         for i, j in combinations(range(schedule.qubits), 2)}
            coefficients = schedule.integrated_phase_coefficients(couplings, duration)
            for state in range(1 << schedule.qubits):
                bits = tuple((state >> i) & 1 for i in range(schedule.qubits))
                output, phase, count = physical_trajectory(schedule, bits, couplings, duration)
                predicted = sum(angle * (-1) ** (bits[i] ^ bits[j])
                                for (i, j), angle in coefficients.items())
                self.assertEqual((output, phase, count), (bits, predicted, schedule.pulse_count))
            for (i, j), angle in coefficients.items():
                native_angle = duration * couplings[i, j]
                if i // 2 == j // 2:
                    self.assertEqual(angle, native_angle)
                else:
                    self.assertLessEqual(abs(angle), epsilon * abs(native_angle))

    def test_random_shift_projection_certificate(self):
        separated = (F(1, 8), F(3, 8), F(5, 8), F(7, 8))
        clustered = (F(1, 12), F(5, 42), F(2, 5), F(3, 5), F(5, 6), F(9, 10))
        for jumps in ((), separated, clustered, (F(0), F(7, 11))):
            for grid in (1, 2, 3, 4, 5, 8):
                with self.subTest(jumps=jumps, grid=grid):
                    loss = average_projection_loss(jumps, grid)
                    self.assertGreaterEqual(loss, 0)
                    self.assertLessEqual(loss, F(2 * len(jumps), 3 * grid))
        self.assertEqual(average_projection_loss(separated, 4), F(2, 3))

    def test_model_rejects_unsupported_parameters(self):
        for pairs, epsilon in ((1, F(0)), (4, F(-1, 2)), (4, F(3, 5)), (257, F(1, 4))):
            with self.subTest(pairs=pairs, epsilon=epsilon), self.assertRaises(ValueError):
                compile_schedule(pairs, epsilon)


if __name__ == "__main__":
    unittest.main(verbosity=2)
