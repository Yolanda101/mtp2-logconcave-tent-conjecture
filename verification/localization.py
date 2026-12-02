"""Exact finite checks for the interior-observation counterexample.

Run with python3 verification/localization.py from the project directory.
The analytic inequalities for the profiles themselves are proved in
paper/localization.tex.
"""

from fractions import Fraction as F
from itertools import combinations


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def subtract(a, b):
    return tuple(x - y for x, y in zip(a, b))


def cross(a, b):
    return tuple(
        a[(j + 1) % 3] * b[(j + 2) % 3] - a[(j + 2) % 3] * b[(j + 1) % 3]
        for j in range(3)
    )


def check():
    vertices = ((0, 0, 0), (0, 0, 1), (0, 1, 1), (2, 2, 2))
    z = (F(4, 5), F(11, 10), F(6, 5))
    weights = (F(1, 5), F(1, 10), F(3, 10), F(2, 5))
    eps = F(1, 10**6)
    radius = F(1, 20)
    assert all(w > 0 for w in weights) and sum(weights) == 1
    assert tuple(dot(weights, column) for column in zip(*vertices)) == z
    a, b, c, d = vertices
    chain = (a, b, c, z, d)
    assert all(all(x <= y for x, y in zip(p, q)) for p, q in zip(chain, chain[1:]))
    assert dot(subtract(b, a), cross(subtract(c, a), subtract(d, a))) != 0
    total = 10**7
    assert tuple(total * eps * w for w in weights) == (2, 1, 3, 4)
    assert total * (1 - eps) == 9_999_990

    # Each pair gives an inward affine facet function n.x + k.
    facets = (((1, 0, 0), 0), ((-1, 1, 0), 0), ((0, -1, 1), 0), ((1, 0, -2), 2))
    for normal, offset in facets:
        vertex_slacks = [dot(v, normal) + offset for v in vertices]
        assert min(vertex_slacks) == 0 and vertex_slacks.count(0) == 3
        slack = dot(z, normal) + offset
        assert slack > 0 and slack**2 > radius**2 * dot(normal, normal)
    normals = (
        (-11, 8, 0), (1, 8, -8), (1, -4, 3),
        (1, 0, -4), (-7, 4, 6), (1, 4, -6),
    )
    indices = []
    for index, ((p, q), normal) in enumerate(zip(combinations(vertices, 2), normals)):
        actual = cross(subtract(q, p), subtract(z, p))
        assert any(actual) and any(normal) and cross(actual, normal) == (0, 0, 0)
        nz = [v for v in normal if v != 0]
        if len(nz) == 1 or len(nz) == 2 and nz[0] * nz[1] < 0:
            indices.append(index)
    assert indices == [0, 3]
    axis = (8, 11, 2)
    assert all(dot(axis, normals[i]) == 0 for i in indices)
    assert any(cross(normals[0], normals[3]))

    distances = [sum(abs(v) for v in subtract(p, z)) for p in vertices]
    mean_distance = dot(weights, distances)
    assert mean_distance == F(58, 25)
    # T-U = log(pi * radius^3 / (32*eps)) + 1 - mean_distance - 2*eps.
    # The elementary inequalities pi>3 and e<3 imply the logarithm exceeds 2.
    assert radius**3 / 32 == F(1, 256000)
    assert 3 * radius**3 / (32 * eps) > 9
    assert 2 + 1 - mean_distance - 2 * eps > F(2, 3)
    print("5 rational sites; verified weights, multiplicities, and full-dimensional simplex.")
    print("6 exact wall normals; bimonotone interior walls AB and BC; axis (8, 11, 2).")
    print("Radius 1/20 and weighted distance 58/25 verified. Analytic likelihood gap > 2/3.")


if __name__ == "__main__":
    check()
