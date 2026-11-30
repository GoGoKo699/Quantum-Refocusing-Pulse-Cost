#!/usr/bin/env python3
"""Compile equal-interval Ising refocusing schedules for a perfect matching."""

from __future__ import annotations

import argparse
from collections.abc import Iterator, Mapping
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from math import isqrt


@dataclass(frozen=True)
class Schedule:
    method: str
    intervals: int
    pair_rows: tuple[int, ...]

    @property
    def qubits(self) -> int:
        return 2 * len(self.pair_rows)

    @property
    def pulse_count(self) -> int:
        return 2 * sum((row ^ (row << 1)).bit_count() for row in self.pair_rows)

    def pulse_boundaries(self) -> Iterator[tuple[int, tuple[int, ...]]]:
        """Yield nonempty boundaries and the physical qubits pulsed there.

        Boundary j is at time jT/intervals. The final boundary restores the frame.
        """
        transitions = [row ^ (row << 1) for row in self.pair_rows]
        for boundary in range(self.intervals + 1):
            targets = tuple(
                qubit
                for pair, row in enumerate(transitions)
                if row & (1 << boundary)
                for qubit in (2 * pair, 2 * pair + 1)
            )
            if targets:
                yield boundary, targets

    def signed_intervals(self, i: int, j: int) -> int:
        """Count equal signs minus opposite signs on a physical edge."""
        if not (0 <= i < self.qubits and 0 <= j < self.qubits):
            raise IndexError("qubit index outside the schedule")
        different = (self.pair_rows[i // 2] ^ self.pair_rows[j // 2]).bit_count()
        return self.intervals - 2 * different

    def overlap(self, i: int, j: int) -> Fraction:
        return Fraction(self.signed_intervals(i, j), self.intervals)

    def integrated_phase_coefficients(
        self, couplings: Mapping[tuple[int, int], Fraction], duration: Fraction
    ) -> dict[tuple[int, int], Fraction]:
        """Return the signed coefficients of Z_i Z_j in the integrated generator."""
        if duration <= 0:
            raise ValueError("duration must be positive")
        coefficients = {}
        for (i, j), strength in couplings.items():
            if i >= j:
                raise ValueError("coupling edges must use i < j")
            coefficients[i, j] = duration * strength * self.overlap(i, j)
        return coefficients


def _pack(bits: Iterator[int], length: int) -> int:
    word = bytearray((length + 7) // 8)
    for index, bit in enumerate(bits):
        word[index // 8] |= bit << (index % 8)
    return int.from_bytes(word, "little")


def _walsh_row(label: int, length: int) -> int:
    return _pack(((label & slot).bit_count() % 2 for slot in range(length)), length)


def _polynomial_mod(value: int, modulus: int) -> int:
    while value.bit_length() >= modulus.bit_length():
        value ^= modulus << (value.bit_length() - modulus.bit_length())
    return value


def _polynomial_gcd(a: int, b: int) -> int:
    while b:
        a, b = b, _polynomial_mod(a, b)
    return a


def _multiply(a: int, b: int, modulus: int) -> int:
    result = 0
    while b:
        if b & 1:
            result ^= a
        a <<= 1
        b >>= 1
    return _polynomial_mod(result, modulus)


def _irreducible_polynomial(degree: int) -> int:
    """Find the first monic irreducible polynomial with constant term one."""
    for modulus in range((1 << degree) + 1, 1 << (degree + 1), 2):
        x = _polynomial_mod(2, modulus)
        frobenius = x
        for _ in range(degree // 2):
            frobenius = _multiply(frobenius, frobenius, modulus)
            if _polynomial_gcd(frobenius ^ x, modulus) != 1:
                break
        else:
            # Any reducible degree-m polynomial has a factor of degree <= m/2.
            return modulus
    raise RuntimeError("no irreducible polynomial at the requested degree")


def _trace(a: int, degree: int, modulus: int) -> int:
    result = a
    for _ in range(degree - 1):
        a = _multiply(a, a, modulus)
        result ^= a
    return result


def _quadratic_row(a: int, degree: int, modulus: int) -> int:
    """Pack the upper-triangular refinement of the Kerdock polar form."""
    length = 1 << (degree + 1)
    scaled_basis = [_multiply(a, 1 << i, modulus) for i in range(degree)]
    trace_basis = [_trace(value, degree, modulus) for value in scaled_basis]
    upper_rows = [0] * (degree + 1)
    for i in range(degree):
        upper_rows[i] = trace_basis[i] << degree
        for j in range(i + 1, degree):
            product = _multiply(scaled_basis[i], scaled_basis[j], modulus)
            entry = _trace(product, degree, modulus) ^ (trace_basis[i] & trace_basis[j])
            upper_rows[i] |= entry << j

    values = bytearray(length)
    for slot in range(1, length):
        least_bit = slot & -slot
        remaining = slot ^ least_bit
        basis_index = least_bit.bit_length() - 1
        values[slot] = values[remaining] ^ ((upper_rows[basis_index] & remaining).bit_count() % 2)
    return _pack(iter(values), length)


def compile_schedule(pairs: int, epsilon: Fraction = Fraction(0)) -> Schedule:
    """Return a deterministic schedule in the proved tolerance regime."""
    epsilon = Fraction(epsilon)
    if pairs < 2:
        raise ValueError("need at least two pairs")
    if not 0 <= epsilon <= Fraction(1, 2) or pairs * epsilon**4 > 1:
        raise ValueError("epsilon must satisfy 0 <= epsilon <= min(1/2, pairs**(-1/4))")

    if pairs * epsilon**2 <= 1:
        length = 1 << (pairs - 1).bit_length()
        rows = tuple(_walsh_row(label, length) for label in range(pairs))
        return Schedule("Walsh", length, rows)

    length = 4
    while length * epsilon**2 < 1 or length * length < 2 * pairs:
        length *= 4
    degree = length.bit_length() - 2
    modulus = _irreducible_polynomial(degree)
    rows = []
    for first_label in range(0, pairs, length):
        parameter = first_label // length
        refinement = _quadratic_row(parameter, degree, modulus)
        label_count = min(length, pairs - first_label)
        rows.extend(refinement ^ _walsh_row(label, length) for label in range(label_count))
    return Schedule("real Kerdock", length, tuple(rows))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pairs", type=int, help="number of designated pairs")
    parser.add_argument("epsilon", type=Fraction, help="per-edge tolerance, for example 1/4")
    parser.add_argument("--show-pulses", action="store_true", help="print every nonempty boundary")
    args = parser.parse_args()
    try:
        schedule = compile_schedule(args.pairs, args.epsilon)
    except ValueError as exc:
        parser.error(str(exc))
    largest = max(abs(schedule.overlap(2 * i, 2 * j)) for i, j in combinations(range(args.pairs), 2))
    print(f"{schedule.method}: {schedule.qubits} qubits, {schedule.intervals} intervals, "
          f"{schedule.pulse_count} addressed X pulses, max unwanted overlap {largest}")
    if args.show_pulses:
        for boundary, targets in schedule.pulse_boundaries():
            print(f"{Fraction(boundary, schedule.intervals)} T: X on {', '.join(map(str, targets))}")


if __name__ == "__main__":
    main()
