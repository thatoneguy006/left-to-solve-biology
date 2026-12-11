"""Exact certificate for Birth–death fixation on a weighted four-cycle."""

import json
from fractions import Fraction
from math import comb, lcm


def reflect(mask):
    return ((mask & 5) << 1) | ((mask & 10) >> 1)


def determinant(matrix):
    work = [row[:] for row in matrix]
    size = len(work)
    previous = sign = 1
    for col in range(size - 1):
        pivot_row = next((i for i in range(col, size) if work[i][col]), None)
        if pivot_row is None:
            return 0
        if pivot_row != col:
            work[col], work[pivot_row] = work[pivot_row], work[col]
            sign = -sign
        pivot = work[col][col]
        for i in range(col + 1, size):
            for j in range(col + 1, size):
                numerator = pivot * work[i][j] - work[i][col] * work[col][j]
                work[i][j], residue = divmod(numerator, previous)
                if residue:
                    raise ArithmeticError("non-exact Bareiss division")
            work[i][col] = 0
        previous = pivot
    return sign * work[-1][-1]


def absorption_system(weights, p, q, quotient):
    """Build the Dirichlet system at r=p/q, with all rates scaled uniformly."""
    a, u, v = weights
    edges = [[0, a, 0, u], [a, 0, u, 0], [0, u, 0, v], [u, 0, v, 0]]
    degrees = [sum(row) for row in edges]
    representative = [min(mask, reflect(mask)) if quotient else mask for mask in range(16)]
    transient = sorted(set(representative[1:15]))
    index = {state: i for i, state in enumerate(transient)}

    def rates(mask):
        result = [0] * 16
        for parent, row in enumerate(edges):
            mutant = (mask >> parent) & 1
            scale = degrees[2 if parent < 2 else 0] * (p if mutant else q)
            for child, weight in enumerate(row):
                if weight and mutant != ((mask >> child) & 1):
                    result[representative[mask ^ (1 << child)]] += weight * scale
        return result

    matrix, boundary = [], []
    for mask in transient:
        jumps = rates(mask)
        if quotient and jumps != rates(reflect(mask)):
            raise ArithmeticError("reflection does not preserve transition rates")
        row = [-jumps[target] for target in transient]
        row[index[mask]] += sum(jumps)
        matrix.append(row)
        boundary.append(jumps[15])

    seeds = [0] * len(transient)
    for v in range(4):
        seeds[index[representative[1 << v]]] += 1
    if quotient:
        seeds = [mass // 2 for mass in seeds]
    bordered = [row + [value] for row, value in zip(matrix, boundary)] + [seeds + [0]]
    return determinant(matrix), -determinant(bordered)


def gap_polynomial(weights, r):
    denominator, numerator = absorption_system(weights, r, 1, quotient=True)
    return 2 * r**3 * denominator - (1 + r + r**2 + r**3) * numerator


def tangency_factor(u, v):
    return u**4 - 4 * u**2 * v - 2 * u * v**2 - 2 * u * v - v**2


def check_tangency_identity():
    # G has degree <= 11 in r and degree <= 16 in each weight variable.
    # These are the integer-scaled Lagrange derivative weights at r=1.
    scale = lcm(*range(1, 12))
    weights = [-sum(scale // j for j in range(1, 12))]
    weights.extend((-1)**(j - 1) * comb(11, j) * (scale // j) for j in range(1, 12))
    for k in range(12):
        expected = 0 if k == 0 else k
        if sum(c * r**k for r, c in enumerate(weights, 1)) != scale * expected:
            raise ArithmeticError("incorrect differentiation weights")

    for u in range(1, 18):
        for v in range(1, 18):
            derivative = sum(c * gap_polynomial((1, u, v), r) for r, c in enumerate(weights, 1))
            positive_factor = (
                4*u**4 + 7*u**3*v + 7*u**3 + 2*u**2*v**2 + 14*u**2*v
                + 2*u**2 + 5*u*v**2 + 5*u*v + 2*v**2
            )
            expected = (
                -64 * u**2 * (u + 1) * (u + v) * (v - 1)**2
                * (2*u**2 + 3*u*v + 3*u + 4*v) * tangency_factor(u, v) * positive_factor
            )
            if derivative != scale * expected:
                raise ArithmeticError("tangency polynomial mismatch")


def quartic(z):
    t = z - 1
    return t**4 - 2*t**3 - 4*t + 4


def curve_denominator(z, r):
    a = (z - 1) * (z**2 + 1)**2 * (z**2 - 2*z + 3)
    b = 2 * (z - 1) * (z**2 + 1)**3
    c = z**8 - 6*z**7 + 32*z**6 - 58*z**5 + 62*z**4 - 26*z**3 - 24*z**2 + 26*z + 9
    d = -(z**2 - 2*z + 3) * (z**6 - 12*z**5 + 15*z**4 - 16*z**3 + 3*z**2 + 12*z + 5)
    return a * (1 + r**6) + b * (r + r**5) + c * (r**2 + r**4) + d * r**3


def check_curve_identities():
    # Here graph weights have degree <= 4 in z, so both determinants have degree <= 64.
    for z in range(2, 67):
        weights = (4*z, 2*z*(z**2 - 1), (z**2 - 1)*(z - 1)**2)
        common = 2**14 * z**10 * (z - 1)**9 * (z + 1)**10 * (z**2 + 1)**9
        for r in range(1, 13):
            denominator, numerator = absorption_system(weights, r, 1, quotient=True)
            g = 2*r**3 * denominator - (1 + r + r**2 + r**3) * numerator
            factor = common * (r + 1)**2
            if denominator != factor * curve_denominator(z, r):
                raise ArithmeticError("denominator polynomial mismatch")
            expected = factor * r**5 * (r - 1)**2 * (z**2 - 2*z - 1)**2 * quartic(z)
            if g != expected:
                raise ArithmeticError("tangent-curve polynomial mismatch")


WITNESS_H = (3042, 8788, 17229, 16155, 17229, 8788, 3042)


def check_witness():
    z = Fraction(3, 2)
    u = (z**2 - 1) / 2
    v = u * (z - 1)**2 / (2*z)
    if (96, 96*u, 96*v) != (96, 60, 5) or tangency_factor(u, v) or quartic(z) <= 0:
        raise ArithmeticError("witness is outside the certified reducer region")
    if any(c <= 0 for c in WITNESS_H):
        raise ArithmeticError("witness denominator must be positive")

    normalization = curve_denominator(z, 0) / WITNESS_H[0]
    for r in range(7):
        h = sum(c * r**k for k, c in enumerate(WITNESS_H))
        if curve_denominator(z, r) != normalization * h:
            raise ArithmeticError("wrong specialization of the degree-six denominator")
    if (z**2 - 2*z - 1)**2 * quartic(z) != 1421 * normalization:
        raise ArithmeticError("wrong specialization of the gap numerator")

    # Separate checks of the resulting rational function on the labeled chain.
    for p, q in [(i, 7) for i in range(1, 24)]:
        r = Fraction(p, q)
        h = sum(c * r**k for k, c in enumerate(WITNESS_H))
        well_mixed = r**3 / (1 + r + r**2 + r**3)
        gap = 1421 * r**5 * (r - 1)**2 / (2 * (1 + r + r**2 + r**3) * h)
        formula = well_mixed - gap
        denominator, numerator = absorption_system((96, 60, 5), p, q, quotient=False)
        if Fraction(numerator, 4*denominator) != formula:
            raise ArithmeticError("full labeled chain disagrees with the witness formula")
        if r != 1 and not gap > 0:
            raise ArithmeticError("strict witness inequality failed")


def main():
    check_tangency_identity()
    check_curve_identities()
    check_witness()
    print(json.dumps({"interval": ["1", "1"]}))


if __name__ == "__main__":
    main()
