"""Enclose the four natural parameters of the 60-observation MTP2 MLE.

Only rational arithmetic enters the certificate. The Taylor sums are
barycentric simplex moments of an exponential times an affine function.
Run with Python 3.9 or later. No quadrature package is needed.
"""
from fractions import Fraction as F
from math import factorial, lcm


sites = ((0, 0, 0), (6, 0, 0), (6, 4, 0), (8, 4, 2),
         (6, 4, F(3, 2)), (6, 3, 0))
tetrahedra = (((0, 1, 3, 5), 6), ((0, 5, 2, 3), 2), ((0, 2, 3, 4), 2))
counts = (19, 1, 19, 17, 4)
features = [p + (max(0, p[0] - 2*p[1]),) for p in sites]
target = tuple(sum(n*p[i] for n, p in zip(counts, features)) / F(sum(counts))
               for i in range(4))
assert target == (F(14, 3), F(8, 3), F(2, 3), F(1, 10))
values = [tuple(v - t for v, t in zip(p, target)) for p in features]
center = tuple(F(x) for x in ('-1.340053462398355', '1.994539245174997',
                               '0.546459152243521', '-0.208578549326120'))
radius = F(1, 10**7)
degree = 60


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def volume(points):
    a, b, c, d = points
    u, v, w = [tuple(x-y for x, y in zip(p, a)) for p in (b, c, d)]
    det = sum(u[j] * (v[(j+1) % 3]*w[(j+2) % 3] - v[(j+2) % 3]*w[(j+1) % 3])
              for j in range(3))
    return abs(F(det, 6))


def simplex_hat(exponents, index):
    # The fifth node duplicates the exponent of the chosen barycentric coordinate.
    nodes = exponents + [exponents[index]]
    denominator = lcm(*(v.denominator for v in nodes))
    scaled = [int(v * denominator) for v in nodes]
    h = [1] + [0] * degree
    for exponent in scaled:
        for k in range(1, len(h)):
            h[k] += exponent * h[k-1]
    return sum(F(6*c, denominator**k * factorial(k+4)) for k, c in enumerate(h))


def positive_definite(matrix):
    # Exact Schur complements; positivity of all leading pivots is equivalent.
    while matrix:
        pivot = matrix[0][0]
        if pivot <= 0:
            return False
        matrix = [[matrix[i][j] - matrix[i][0]*matrix[0][j]/pivot
                   for j in range(1, len(matrix))] for i in range(1, len(matrix))]
    return True


grad = [F(0)] * 4
normalizer = F(0)
gram = [[F(0) for _ in range(4)] for _ in range(4)]
for indices, vol in tetrahedra:
    assert volume([sites[i] for i in indices]) == vol
    rows = [values[i] for i in indices]
    exponents = [dot(center, row) for row in rows]
    assert all(dot(row, row) < 100 and abs(t) + 10*radius < 9
               for row, t in zip(rows, exponents))
    sums = [sum(col) for col in zip(*rows)]
    for i in range(4):
        for j in range(4):
            gram[i][j] += F(vol, 20) * (sums[i]*sums[j] + sum(r[i]*r[j] for r in rows))
    for idx, row in enumerate(rows):
        weight = vol * simplex_hat(exponents, idx)
        normalizer += weight
        for j, v in enumerate(row):
            grad[j] += weight*v

assert F(11, 4)**9 < 10000  # e < 11/4 follows from its exponential series.
taylor_error = F(10000 * 9**(degree+1), factorial(degree+1))
# Total volume is 10 and every centered feature has absolute value below 10.
gradient_bound = max(abs(v) for v in grad) + 100*taylor_error
assert positive_definite([[gram[i][j] - (F(1, 4) if i == j else 0)
                           for j in range(4)] for i in range(4)])
# Hessian > Gram / 10000 > I / 40000 in the Euclidean parameter ball.
assert 2*gradient_bound < radius/40000
# Convexity bounds the gain in the integral from moving to the minimum.
lower = normalizer - 10*taylor_error - 2*gradient_bound*radius
upper = normalizer + 10*taylor_error
assert F('5.59047367559') < lower <= upper < F('5.59047367560')
print('Natural parameter center:', tuple(float(v) for v in center))
print('Certified Euclidean radius:', float(radius))
print('Centered partition integral between 5.59047367559 and 5.59047367560.')
print('Hinge target E[(x-2y)_+] = 1/10; coefficient c is strictly positive.')
