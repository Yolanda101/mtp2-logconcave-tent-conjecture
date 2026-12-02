"""Exact four-corner certificate for the normalized fixed-height obstruction."""

from fractions import Fraction as F
from itertools import product


def barycentric(point):
    x, y, z = point
    return (1 - z + x/2, z-y, y-x, x/2)


def main():
    z = (F(4, 5), F(11, 10), F(6, 5))
    p = barycentric(z)
    assert p == (F(1, 5), F(1, 10), F(3, 10), F(2, 5))
    center = (z[0]/3, (z[1]+1)/3, (z[2]+1)/3)
    H = {}
    for sigma, tau in product((-1, 1), repeat=2):
        point = (center[0] + F(sigma, 25), center[1] + F(tau, 200), center[2])
        coords = barycentric(point)
        assert min(coords) > 0 and sum(coords) == 1
        pieces = [coord / weight for coord, weight in zip(coords, p)]
        assert pieces[0] > 1 and pieces[2] > 1
        assert pieces[1] == F(1, 3) - F(tau, 20)
        assert pieces[3] == F(1, 3) + F(sigma, 20)
        H[sigma, tau] = min(pieces)

    defect = H[1, -1] + H[-1, 1] - H[-1, -1] - H[1, 1]
    assert defect == F(1, 10)
    # The three edge vectors from A to B,C,D give determinant -2.
    vertices = ((0, 0, 1), (0, 1, 1), (2, 2, 2))
    a, b, c = vertices
    det = sum(a[i]*(b[(i+1)%3]*c[(i+2)%3] - b[(i+2)%3]*c[(i+1)%3])
              for i in range(3))
    volume = F(abs(det), 6)
    gap = (defect/2) * min(p) * volume / 4
    assert volume == F(1, 3) and gap == F(1, 2400)
    gradients = ((F(5, 2), F(0), F(-5)), (F(0), F(-10), F(10)),
                 (F(-10, 3), F(10, 3), F(0)), (F(5, 4), F(0), F(0)))
    ga, gb, gc, gd = gradients
    q = tuple((2*x + y)/3 for x, y in zip(ga, gb))
    assert q == (F(5, 3), F(-10, 3), F(0))
    for left, right in ((gc, gd), (gc, q), (gd, q)):
        assert (left[0]-right[0])*(left[1]-right[1]) < 0 and left[2] == right[2]
    assert (gc[0]-gd[0])*(q[1]-gd[1]) != (q[0]-gd[0])*(gc[1]-gd[1])
    for vertex in ((0, 0, 0),) + vertices:
        values = [1+sum(g[j]*(vertex[j]-z[j]) for j in range(3)) for g in (gc, gd, q)]
        assert min(values) == 0
    print("Three distinct bimonotone ridges bound the gradient triangle, which includes two vertices of T.")
    print(f"Normalized supermodularity defect: {defect}.")
    print(f"Every feasible fixed-height interpolant has integral excess at least {gap}.")


if __name__ == "__main__":
    main()
