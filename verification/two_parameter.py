"""Check the five-region and nine-node certificates using rational geometry."""

from fractions import Fraction as F
from itertools import combinations

from bipyramid_cells import cross, dot, join, meet, vertices


def minus(a, b):
    return tuple(x - y for x, y in zip(a, b))


def full_dimension(points):
    for a, b, c, d in combinations(points, 4):
        if dot(minus(b, a), cross(minus(c, a), minus(d, a))):
            return True
    return False


def compare(f, g):
    """Convert the affine comparison f <= g to n.x <= c, intercept last."""
    d = minus(f, g)
    return d[:3], -d[3]


def check(r, s):
    b = 1 / r
    nodes = {
        'A': (0, 0, 0), 'B': (1, 0, 0), 'C': (1, 1, 0),
        'D': (r, s, 1), 'E': (1, 1, b), 'J': (1, s*b, b),
        'K': (1, s*b, 0), 'N': (1 + (r-1)*b, 1, b),
        'R': (1 + (r-1)*b, s*b, b),
    }
    name = {point: label for label, point in nodes.items()}
    support = [((0, 0, -1), 0), ((0, -1, s), 0), ((-1, 1, 0), 0),
               ((-1, 0, r), 0), ((1, 0, 1-r), 1),
               ((1-s, r-1, 0), r-s)]
    assert {name[v] for v in vertices(support)} == set('ABCDE')
    L = [(0, 0, r, 0), (0, 1/(1-s*b), -s/(1-s*b), 0),
         (0, -r/(s-1), r, r/(s-1))]
    U = [(0, 0, r, 0), (-r/(r-1), 0, r, r/(r-1))]
    cells = []
    for f in L:
        for g in U:
            chamber = [compare(f, h) for h in L if h != f]
            chamber += [compare(g, h) for h in U if h != g]
            corners = vertices(support + chamber)
            if full_dimension(corners):
                cells.append(''.join(sorted(name[v] for v in corners)))
    assert len(cells) == 5 and set(''.join(cells)) == set('ABCDEJN')
    for label, v in nodes.items():
        test = (*v, 1)
        value = tuple(min(dot(f, test) for f in family) for family in (L, U))
        assert value == {'J': (0, 1), 'N': (1, 0), 'E': (1, 1)}.get(label, (0, 0))
    pairs = {}
    for (p, a), (q, z) in combinations(nodes.items(), 2):
        lower, upper = meet(a, z), join(a, z)
        if lower not in (a, z):
            pairs[p + q] = name[lower] + name[upper]
    assert pairs == {'CJ': 'KE', 'CR': 'KN', 'ER': 'JN'}
    negative_plane = (1, -r/s, 0)
    neg_cells = [vertices(support + [(tuple(e*t for t in negative_plane), 0)])
                 for e in (-1, 1)]
    assert {''.join(sorted(name[v] for v in corners)) for corners in neg_cells} == {
        'ABDK', 'ACDEK'}
    return cells


if __name__ == '__main__':
    for r, s in [(F(3), F(2)), (F(7, 4), F(5, 4)), (F(9, 8), F(17, 16))]:
        print(f'r={r}, s={s}:', ', '.join(check(r, s)))
    print('Verified both height chambers and all meet/join comparisons.')
