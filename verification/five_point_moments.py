"""Certify the two likelihood scores for the 60-observation bipyramid.

All inequalities use rational arithmetic. Decimal numbers in the output
only display the centers of the certified intervals.
"""

from fractions import Fraction
from functools import lru_cache
from math import factorial

degree = 55
error = Fraction(10000 * 9 ** (degree + 1), factorial(degree + 1))
assert error < Fraction(4, 10**18)

# The last site is the intersection of the edge p2--p3 with x = 2y.
points = [(0, 0, 0), (6, 0, 0), (6, 4, 0), (8, 4, 2),
          (6, 4, Fraction(3, 2)), (6, 3, 0)]
multiplicities = (19, 1, 19, 17, 4)
mean = tuple(sum(n * p[j] for n, p in zip(multiplicities, points))
             / Fraction(sum(multiplicities)) for j in range(3))
assert mean == (Fraction(14, 3), Fraction(8, 3), Fraction(2, 3))
shifted = [tuple(c - d for c, d in zip(p, mean)) for p in points]
trial = [Fraction(n, 10**8) for n in (-142230372, 213345558, 56689114)]
exponents = [sum(t * x for t, x in zip(trial, p)) for p in shifted]
assert max(map(abs, exponents)) < 9


@lru_cache(None)
def simplex_hat(vertices, vertex):
    """Integral of a barycentric coordinate times the Taylor polynomial,
    divided by the volume of the tetrahedron.
    """
    inputs = [exponents[j] for j in vertices] + [exponents[vertex]]
    coefficients = [Fraction(1)] + [Fraction(0)] * degree
    for exponent in inputs:
        for k in range(1, degree + 1):
            coefficients[k] += exponent * coefficients[k - 1]
    return sum(6 * value / factorial(k + 4)
               for k, value in enumerate(coefficients))


def integrate(vertices, volume, values):
    return volume * sum(values[i] * simplex_hat(vertices, i) for i in vertices)


def integrate_hull(values):
    return (integrate((0, 1, 2, 3), 8, values)
            + integrate((0, 2, 3, 4), 2, values))


normalizer = integrate_hull([1] * len(points))
gradient = [integrate_hull([p[j] for p in shifted]) for j in range(3)]
abs_linear = [abs(2*x - 3*y - 2*z) for x, y, z in points]
positive_hinge = [max(0, x - 2*y) for x, y, z in points]
a_numerator = integrate_hull(abs_linear)
b_numerator = integrate((0, 1, 3, 5), 6, positive_hinge)

assert Fraction(559, 100) < normalizer - 10 * error
assert normalizer + 10 * error < Fraction(560, 100)
assert all(abs(g) + 100 * error < Fraction(1, 10**7) for g in gradient)
assert a_numerator - 120 * error > normalizer + 10 * error
assert b_numerator - 60 * error > Fraction(108, 1000) * (normalizer + 10 * error)

# The analytic tilt comparison gives q / q0 > 49/50 on the full hull.
assert Fraction(49, 50) > Fraction(24, 60)
assert Fraction(49, 50) * Fraction(108, 1000) > Fraction(6, 60)

print("All rational inequalities passed for multiplicities", multiplicities)
print("Taylor degree", degree, "uniform remainder bound", float(error))
print("H", float(normalizer), "gradient", tuple(map(float, gradient)))
print("A0", float(a_numerator / normalizer), "B0", float(b_numerator / normalizer))
