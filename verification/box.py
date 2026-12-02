"""Check the signed-measure identity and the explicit finite-noise bound in box.tex."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


LEVELS = ((0, 1), (0, 1), (0, 1, 2))
GRID = tuple(product(*LEVELS))
ORBIT_WEIGHTS = {(0, 1, 1): 1, (0, 1, 3): 5, (1, 1, 0): 1, (1, 1, 2): 4}


def square_atoms(base, axes):
    """Return the signed corner masses for one adjacent square."""
    for first, second in product((0, 1), repeat=2):
        corner = list(base)
        corner[axes[0]] += first
        corner[axes[1]] += second
        yield tuple(corner), 1 if first == second else -1


def orbit_label(base, axes):
    center = tuple(2 * x + (i in axes) for i, x in enumerate(base))
    x, y, z = center
    return min((x, y, z), (y, x, z), (2 - x, 2 - y, 4 - z), (2 - y, 2 - x, 4 - z))


def elementary_squares():
    for axes in combinations(range(3), 2):
        for base in GRID:
            if all(base[axis] < max(LEVELS[axis]) for axis in axes):
                yield base, axes


def canonical_coefficients(error):
    """Apply the bounded square expansion from the manuscript."""
    coefficients = {}
    for base, axes in elementary_squares():
        x, y, z = base
        if axes == (0, 1):
            selected = (p for p in GRID if p[0] > x and p[1] > y and p[2] == z)
        elif axes == (0, 2) and y == 0:
            selected = (p for p in GRID if p[0] > x and p[2] > z)
        elif axes == (1, 2) and x == 0:
            selected = (p for p in GRID if p[1] > y and p[2] > z)
        else:
            selected = ()
        coefficients[base, axes] = sum(error.get(p, 0) for p in selected)
    return coefficients


def assemble(coefficients):
    measure = dict.fromkeys(GRID, 0)
    for (base, axes), weight in coefficients.items():
        for p, sign in square_atoms(base, axes):
            measure[p] += sign * weight
    return measure


def main():
    mult = {(0, 0, 2): 1, (1, 1, 0): 1, (0, 1, 1): 2, (1, 0, 1): 2}
    assert sum(mult.values()) == 6 and all(sum(p) == 2 for p in mult)
    marginals = [
        [F(sum(n for p, n in mult.items() if p[axis] == k), 6) for k in levels]
        for axis, levels in enumerate(LEVELS)
    ]
    assert marginals == [[F(1, 2)] * 2, [F(1, 2)] * 2, [F(1, 6), F(2, 3), F(1, 6)]]
    delta = {
        p: prod(marginals[axis][p[axis]] for axis in range(3)) - F(mult.get(p, 0), 6)
        for p in GRID
    }
    squares = tuple(elementary_squares())
    counts = Counter(orbit_label(*square) for square in squares)
    assert [counts[key] for key in sorted(ORBIT_WEIGHTS)] == [4, 4, 2, 1]
    coeff = {square: F(ORBIT_WEIGHTS[orbit_label(*square)], 72) for square in squares}
    assert assemble(coeff) == delta and min(coeff.values()) == F(1, 72)
    for square in squares:
        atom = assemble({square: 1})
        assert assemble(canonical_coefficients(atom)) == atom
    a = 10000
    r_bound = F(1, a * a)
    b = F(24, a) / (1 - r_bound) + 2 * r_bound
    assert 4 * b < F(1, 72) and b < F(1, 6)
    gap = F(1, 72) - 4 * b
    print("12 sites, 11 elementary squares, 4 orbits. All 12 masses match exactly.")
    print("The limiting measure is the six-observation law with counts 1, 1, 2, 2.")
    print(f"At a={a}, the minimum certified square coefficient is at least {gap}.")
    print("The fitted z moment is strictly between 1/3 - 1/6 and 1/3 + 1/6.")


if __name__ == "__main__":
    main()
