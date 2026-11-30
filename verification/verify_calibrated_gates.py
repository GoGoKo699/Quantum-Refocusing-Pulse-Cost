#!/usr/bin/env python3
"""Finite checks for programming matched-pair Ising gates after calibration."""

from fractions import Fraction
from itertools import combinations, product
from math import acos, atan2, cos, dist, hypot, isclose, pi, sin, sqrt


TOLERANCE = 2e-12
IDENTITY = (1.0, 0.0, 0.0, 0.0)
ZERO = (0.0, 0.0, 0.0, 0.0)


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def walsh_windows(attenuations):
    """Yield exact normalized durations and site signs for the repeated profile."""
    thresholds = [(1 + attenuation) / 2 for attenuation in attenuations]
    cuts = sorted({Fraction(0), Fraction(1), *thresholds})
    slots = 1 << len(attenuations).bit_length()
    for slot in range(slots):
        for start, end in zip(cuts, cuts[1:]):
            signs = []
            for row, threshold in enumerate(thresholds, start=1):
                walsh_sign = (-1) ** ((row & slot).bit_count() % 2)
                within_slot = 1 if start < threshold else -1
                signs.extend((walsh_sign, walsh_sign * within_slot))
            yield (end - start) / slots, signs


def check_walsh_programming():
    couplings = list(map(Fraction, ["3/2", "-2", "5/3", "-4", "1"]))
    estimates = list(map(Fraction, ["4/3", "-2", "7/4", "-3", "1"]))
    targets = list(map(Fraction, ["1/2", "-1/4", "0", "3/5", "-1"]))
    for pairs in (1, 2, 3, 5):
        site_count = 2 * pairs
        attenuations = [targets[b] / estimates[b] for b in range(pairs)]
        site_times = [Fraction(0)] * site_count
        overlaps = {edge: Fraction(0) for edge in combinations(range(site_count), 2)}
        previous = [1] * site_count
        pulses = 0
        time = Fraction(0)
        for duration, signs in walsh_windows(attenuations):
            time += duration
            pulses += sum(old != new for old, new in zip(previous, signs))
            previous = signs
            for site, sign in enumerate(signs):
                site_times[site] += duration * sign
            for left, right in overlaps:
                overlaps[left, right] += duration * signs[left] * signs[right]
        pulses += previous.count(-1)
        require(time == 1, "free-evolution windows must fill the requested time")
        require(all(mean == 0 for mean in site_times), "static fields must cancel")
        for left, right in overlaps:
            coefficient = overlaps[left, right]
            block = left // 2
            if block == right // 2:
                expected = targets[block] * couplings[block] / estimates[block]
                require(coefficient * couplings[block] == expected, "wrong programmed pair angle")
            else:
                require(coefficient == 0, "a cross-pair interaction survives")
        slots = 1 << pairs.bit_length()
        require(pulses <= pairs * (3 * slots + 1), "pulse bound exceeded")


def multiply(left, right):
    """Multiply the coefficients of wI − i(xX + yY + zZ)."""
    a, x, y, z = left
    b, u, v, w = right
    return (
        a * b - x * u - y * v - z * w,
        a * u + b * x + y * w - z * v,
        a * v + b * y + z * u - x * w,
        a * w + b * z + x * v - y * u,
    )


def rotation(angle, axis):
    sine = sin(angle)
    return (cos(angle), sine * sin(axis), 0.0, sine * cos(axis))


def bb1_segments(target):
    phase = acos(-target / (2 * pi))
    return ((target, 0.0), (pi / 2, phase), (pi, 3 * phase), (pi / 2, phase))


def bb1_unitary(target, fraction):
    unitary = IDENTITY
    for angle, axis in bb1_segments(target):
        unitary = multiply(rotation(angle * (1 + fraction), axis), unitary)
    return unitary


def scaled(vector, factor):
    return tuple(factor * value for value in vector)


def add(*vectors):
    return tuple(sum(values) for values in zip(*vectors))


def bb1_taylor(target):
    """Return the constant, linear and quadratic Taylor coefficients in error."""
    constant, linear, quadratic = IDENTITY, ZERO, ZERO
    for angle, axis in bb1_segments(target):
        r0 = rotation(angle, axis)
        r1 = scaled(rotation(angle + pi / 2, axis), angle)
        r2 = scaled(r0, -(angle**2) / 2)
        constant, linear, quadratic = (
            multiply(r0, constant),
            add(multiply(r1, constant), multiply(r0, linear)),
            add(multiply(r2, constant), multiply(r1, linear), multiply(r0, quadratic)),
        )
    return constant, linear, quadratic


def lifted_matrix(vector):
    """Represent the Pauli axes as ZX, IY and ZZ on each matched pair."""
    w, x, y, z = vector
    return (
        (w - 1j * z, -1j * x - y, 0, 0),
        (-1j * x + y, w + 1j * z, 0, 0),
        (0, 0, w + 1j * z, 1j * x - y),
        (0, 0, 1j * x + y, w - 1j * z),
    )


def check_lift_norm(vector):
    matrix = lifted_matrix(vector)
    norm_squared = sum(component**2 for component in vector)
    for left, right in product(range(4), repeat=2):
        element = sum(row[left].conjugate() * row[right] for row in matrix)
        expected = norm_squared if left == right else 0
        require(abs(element - expected) <= TOLERANCE, "lift changed the operator norm")


def check_bb1():
    for target in (-0.7, -0.2, 0.0, 0.15, pi / 4):
        desired = rotation(target, 0.0)
        constant, linear, quadratic = bb1_taylor(target)
        require(dist(constant, desired) <= TOLERANCE, "nominal BB1 gate is wrong")
        require(dist(linear, ZERO) <= TOLERANCE, "linear BB1 error did not cancel")
        require(dist(quadratic, ZERO) <= TOLERANCE, "quadratic BB1 error did not cancel")
        action = 2 * pi + abs(target)
        for error in (-0.3, -0.1, -0.01, -0.001, 0.001, 0.01, 0.1, 0.3):
            residual = add(bb1_unitary(target, error), scaled(desired, -1))
            check_lift_norm(residual)
            bound = (action * abs(error)) ** 3 / 6
            require(dist(residual, ZERO) <= bound + TOLERANCE, "BB1 cubic remainder exceeded")


def palindrome_and_derivative(x, p, q):
    unitary, derivative = IDENTITY, ZERO
    axes = ((1, 0), (0, 1), (-2 + p, -2 + q), (0, 1), (1, 0))
    for along_q, along_p in axes:
        strength = hypot(along_q, along_p)
        angle = x * strength
        sine, cosine = sin(angle), cos(angle)
        rotation_value = (cosine, sine * along_q / strength, 0, sine * along_p / strength)
        rotation_derivative = (-strength * sine, cosine * along_q, 0, cosine * along_p)
        derivative = add(multiply(rotation_derivative, unitary),
                         multiply(rotation_value, derivative))
        unitary = multiply(rotation_value, unitary)
    return unitary, derivative


def stationary_palindrome(s):
    p, q = -4 * s**2, 8 * s**2
    step = 1e-6
    for _ in range(12):
        unitary, (_, dq, _, dp) = palindrome_and_derivative(s, p, q)
        if hypot(dq, dp) < TOLERANCE:
            return p, q, unitary
        p_forward = palindrome_and_derivative(s, p + step, q)[1]
        p_backward = palindrome_and_derivative(s, p - step, q)[1]
        q_forward = palindrome_and_derivative(s, p, q + step)[1]
        q_backward = palindrome_and_derivative(s, p, q - step)[1]
        a = (p_forward[1] - p_backward[1]) / (2 * step)
        b = (q_forward[1] - q_backward[1]) / (2 * step)
        c = (p_forward[3] - p_backward[3]) / (2 * step)
        d = (q_forward[3] - q_backward[3]) / (2 * step)
        determinant = a * d - b * c
        p -= (d * dq - b * dp) / determinant
        q -= (a * dp - c * dq) / determinant
    raise AssertionError("stationary palindrome root did not converge")


def check_shrinking_palindrome():
    x = 0.001
    (_, along_q, out_of_plane, along_p), _ = palindrome_and_derivative(x, 0, 0)
    require(dist((along_q / x**3, along_p / x**3), (4 / 3, -8 / 3)) < 5e-5,
            "wrong uncorrected cubic coefficient")
    require(abs(out_of_plane) <= TOLERANCE, "palindrome did not stay in its plane")
    for s in (0.12, 0.06, 0.03, 0.015):
        p, q, nominal = stationary_palindrome(s)
        _, derivative = palindrome_and_derivative(s, p, q)
        require(dist(derivative, ZERO) < TOLERANCE, "stationary quaternion moved at first order")
        nominal_angle = atan2(hypot(*nominal[1:]), nominal[0])
        require(abs(nominal_angle / s**3 - 8 * sqrt(5) / 3) < 15 * s**2,
                "nominal angle lacks the predicted small-action scale")
        for fraction in (-0.2, -0.02, -0.002, 0.002, 0.02, 0.2):
            implemented, _ = palindrome_and_derivative(s * (1 + fraction), p, q)
            error = dist(implemented, nominal)
            require(error <= 3 * nominal_angle * fraction**2 + TOLERANCE,
                    "shrinking-palindrome error exceeded the quadratic check")


def check_tensor_arc():
    principal = (-0.12, 0.21, -0.03, 0.19)
    wrapped = tuple(angle + (index - 1) * pi for index, angle in enumerate(principal))
    relative = tuple((angle + pi / 2) % pi - pi / 2 for angle in wrapped)
    arc_radius = sum(abs(angle) for angle in relative)
    phases = [sum(sign * angle for sign, angle in zip(signs, relative))
              for signs in product((-1, 1), repeat=len(relative))]
    require(isclose(arc_radius, sum(map(abs, principal))), "phase reduction changed the arc")
    require(isclose(min(phases), -arc_radius), "lower spectral arc endpoint fell short")
    require(isclose(max(phases), arc_radius), "upper spectral arc endpoint fell short")
    require(isclose(min(map(cos, phases)), cos(arc_radius)), "wrong supporting line")
    witness = abs(sin((max(phases) - min(phases)) / 2))
    require(isclose(witness, sin(arc_radius)), "wrong balanced-superposition witness")
    epsilon = 0.2
    small_angles = [0.08] * 4
    require(all(abs(sin(angle)) <= epsilon for angle in small_angles), "bad singleton test")
    require(abs(sin(sum(small_angles[:3]))) > epsilon, "subset test missed a global error")


def check_helstrom():
    for phase in (0.01, 0.2, 0.6):
        for copies in (1, 7, 31):
            overlap = cos(phase) ** copies
            perpendicular = sqrt(1 - overlap**2)
            difference = ((perpendicular**2, -overlap * perpendicular),
                          (-overlap * perpendicular, -(perpendicular**2)))
            determinant = difference[0][0] * difference[1][1] - difference[0][1] ** 2
            trace_distance = sqrt(-determinant)
            success = (1 + trace_distance) / 2
            require(isclose(success, (1 + sqrt(1 - cos(phase)**(2 * copies))) / 2),
                    "tensor-copy Helstrom probability differs from the two-state matrix")


if __name__ == "__main__":
    check_walsh_programming()
    check_bb1()
    check_shrinking_palindrome()
    check_tensor_arc()
    check_helstrom()
    print("Walsh, BB1, shrinking palindrome, tensor arc and Helstrom checks passed.")
