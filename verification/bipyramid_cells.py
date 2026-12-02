"""Exact cell and height certificates for the five-site MTP2 likelihood.

Run with python3 verification/bipyramid_cells.py. All geometry is rational.
"""

from fractions import Fraction as F
from itertools import combinations, product


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def cross(u, v):
    return (u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0])


def vertices(halfspaces):
    """Enumerate vertices of a bounded 3D intersection n.x <= c."""
    result = set()
    for (u, a), (v, b), (w, c) in combinations(halfspaces, 3):
        vw, wu, uv = cross(v, w), cross(w, u), cross(u, v)
        det = dot(u, vw)
        if det == 0:
            continue
        point = tuple(F(a * i + b * j + c * k, det) for i, j, k in zip(vw, wu, uv))
        if all(dot(n, point) <= bound for n, bound in halfspaces):
            result.add(point)
    return result


P = [((0, -1, 2), 0), ((0, 0, -1), 0), ((1, 0, -1), 6),
     ((-1, 0, 4), 0), ((-2, 3, 0), 0), ((0, 1, 0), 4)]
sites = {'A': (0, 0, 0), 'B': (6, 0, 0), 'C': (6, 4, 0),
         'D': (8, 4, 2), 'E': (6, 4, F(3, 2)), 'J': (6, 3, F(3, 2)),
         'K': (6, 3, 0), 'N': (F(15, 2), 4, F(3, 2)),
         'R': (F(15, 2), 3, F(3, 2))}
names = {p: name for name, p in sites.items()}


def subdivision(cuts):
    cells = {}
    for signs in product((1, -1), repeat=len(cuts)):
        inequalities = [(tuple(s * x for x in n), s * b) for s, (n, b) in zip(signs, cuts)]
        corners = vertices(P + inequalities)
        cells[signs] = ''.join(sorted(names[p] for p in corners))
    return cells


def mix(p, q, t):
    return tuple((1 - t) * x + t * y for x, y in zip(p, q))


def meet(p, q):
    return tuple(map(min, p, q))


def join(p, q):
    return tuple(map(max, p, q))


def templates(p):
    x, y, z = p
    return (-F(1, 6) * max(x - 2 * y, 0),
            min(F(2, 3) * z, y - 2 * z),
            F(2, 3) * (z - max(x - 6, 0)))


def check_sharp_bound():
    # Normalized r=2 support in Section "A one-parameter family".
    a, b, c, d, e = ((0, 0, 0), (1, 0, 0), (1, 1, 0),
                     (2, 1, 1), (1, 1, F(1, 2)))
    original = (a, b, c, d, e)
    counts = (1, 4, 1, 1, 5)

    def determinant_volume(vertices):
        p0, *rest = vertices
        rows = [tuple(x - y for x, y in zip(p, p0)) for p in rest]
        r, s, t = rows
        return abs(sum(r[i] * (s[(i+1) % 3] * t[(i+2) % 3]
                              - s[(i+2) % 3] * t[(i+1) % 3]) for i in range(3))) / F(6)

    def symmetry(p):
        x, y, z = p
        return 1 - y + 2*z, 1 - x + 2*z, z

    def two_hinges(p):
        x, y, z = p
        return min(2*z, 2*(y-z)), 2*z-2*max(x-1, 0)

    j, n, k = mix(a, d, F(1, 2)), mix(c, d, F(1, 2)), (1, F(1, 2), 0)
    assert tuple(map(symmetry, original)) == (c, b, a, d, e)
    assert symmetry(j) == n and symmetry(n) == j
    for p in (*original, j, n):
        assert two_hinges(symmetry(p)) == tuple(reversed(two_hinges(p)))
    tet1, tet2 = (a, b, c, d), (a, c, d, e)
    v1, v2 = map(determinant_volume, (tet1, tet2))
    assert v1 == 2*v2
    mean = tuple(sum(n*p[i] for n, p in zip(counts, original))/F(12) for i in range(3))
    assert mean == (1, F(7, 12), F(7, 24))
    for i in range(3):
        total = v1*sum(p[i] for p in tet1) + v2*sum(p[i] for p in tet2)
        assert mean[i] == total / (4*(v1+v2))
    left_vol = determinant_volume((a,b,c,j)) + determinant_volume((a,c,j,e))
    assert left_vol == (v1+v2)/2
    uniform_f1 = 2*mean[2] - 2*left_vol/(4*(v1+v2))
    uniform_hinge = determinant_volume((a,b,d,k))/(4*(v1+v2))
    assert F(counts[4],12)-uniform_f1 == F(1,12)
    assert uniform_hinge - F(counts[1],12) == -F(1,4)
    print('12-observation sharpness: mean, symmetry, and scores +1/12 and -1/4 verified.')


def main():
    assert vertices(P) == {sites[i] for i in 'ABCDE'}
    first = subdivision([((1, -2, 0), 0)])
    second = subdivision([((1, 0, 0), 6), ((0, 3, -8), 0)])
    print('One-plane cells:', first)
    print('Two-plane cells:', second)
    assert first == {(1,): 'ACDEK', (-1,): 'ABDK'}
    assert second == {(1, 1): 'ABEJ', (1, -1): 'ABCE',
                      (-1, 1): 'BDEJN', (-1, -1): 'BCEN'}
    A, B, C, D, E, J, K, N, R = (sites[i] for i in 'ABCDEJKNR')
    assert mix(A, D, F(3, 4)) == J
    assert mix(C, D, F(3, 4)) == N
    assert mix(B, D, F(3, 4)) == R
    assert (meet(C, J), join(C, J)) == (K, E)
    assert (meet(R, E), join(R, E)) == (J, N)
    assert [templates(p) for p in (A, B, C, D, E)] == [
        (0, 0, 0), (-1, 0, 0), (0, 0, 0), (0, 0, 0), (0, 1, 1)]
    assert (templates(J)[1:], templates(N)[1:]) == ((0, 1), (1, 0))
    def affine_data(p):
        x, y, z = p
        return -F(2, 3) * x + y + F(2, 3) * z

    for p in (A, B, C, D, E):
        u, v, w = templates(p)
        assert 4 * u + v == affine_data(p) == 4 * u + w
    for p in (K, J, N):
        u, v, w = templates(p)
        assert 4 * u + v >= affine_data(p) and 4 * u + w >= affine_data(p)
    weights = [F(n, 60) for n in (19, 1, 19, 17, 4)]
    assert sum(weights) == 1
    mean = tuple(dot(weights, column) for column in zip(A, B, C, D, E))
    assert mean == (F(14, 3), F(8, 3), F(2, 3))
    assert dot(weights, [max(p[0] - 2 * p[1], 0) for p in (A, B, C, D, E)]) == F(1, 10)
    print('Verified all cell vertices, meet/join relations, nodal heights and four sample moments.')


if __name__ == '__main__':
    main()
    check_sharp_bound()
