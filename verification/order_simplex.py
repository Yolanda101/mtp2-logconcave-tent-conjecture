"""Exact finite checks for the interval-cover construction in order-simplex.tex."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement


def node(d, i, j, t):
    return (Q(1),) * i + (t,) * (j - i) + (Q(0),) * (d - j)


def hat(u, t):
    return min(u / t, (1 - u) / (1 - t))


def barycentric(x):
    # Coordinates at prefix vertices of an order simplex on [0,1].
    extended = (Q(1), *x, Q(0))
    return tuple(u - v for u, v in zip(extended, extended[1:]))


def prefix_costs(d, heights):
    # Each edge adds one interval to the union, represented as a bit mask.
    costs = {0: Q(0)}
    for covered in range(1 << d):
        if covered not in costs:
            continue
        for (i, j), price in heights.items():
            enlarged = covered | ((1 << j) - (1 << i))
            amount = costs[covered] + price
            if enlarged not in costs or amount < costs[enlarged]:
                costs[enlarged] = amount
    prefix = [(1 << j) - 1 for j in range(d + 1)]
    return [min(v for m, v in costs.items() if m & p == p) for p in prefix]


def check(d, t):
    indices = list(combinations_with_replacement(range(d + 1), 2))
    nodes = {(i, j): node(d, i, j, t) for i, j in indices}

    def raw(x):
        # The ridge has an oppositely signed pair of normal coordinates.
        return sum(k * hat(u, t) for k, u in enumerate(x, 1)) - abs(2*x[0] - x[-1] - t)

    vertex_heights = [raw(nodes[i, i]) for i in range(d + 1)]

    def centered(x):
        return raw(x) - sum(a*b for a, b in zip(barycentric(x), vertex_heights))

    scale = centered(nodes[0, d])
    assert scale > 0
    heights = {ij: centered(x) / scale for ij, x in nodes.items()}
    assert min(heights.values()) == 0 and heights[0, d] == 1
    for i, k, j, l in combinations_with_replacement(range(d + 1), 4):
        pair = list(zip(nodes[i, l], nodes[k, j]))
        assert tuple(map(min, pair)) == nodes[i, j]
        assert tuple(map(max, pair)) == nodes[k, l]
        assert heights[i, j] + heights[k, l] >= heights[i, l] + heights[k, j]

    costs = prefix_costs(d, heights)
    weights = [v - u for u, v in zip(costs, costs[1:])]
    assert min(weights) >= 0 and sum(weights) == 1
    assert all(sum(weights[i:j]) <= heights[i, j] for i, j in indices)

    grid = sorted({Q(0), t/2, t, (1+t)/2, Q(1)})
    for increasing in combinations_with_replacement(grid, d):
        x = tuple(reversed(increasing))
        s = sum(u >= t for u in x)
        high = barycentric(tuple((u-t)/(1-t) for u in x[:s]))
        low = barycentric(tuple(u/t for u in x[s:]))
        atoms = [(a*b, nodes[i, s+k]) for i, a in enumerate(high)
                 for k, b in enumerate(low) if a*b]
        assert sum(m for m, _ in atoms) == 1
        assert tuple(sum(m*p[j] for m, p in atoms) for j in range(d)) == x
        fitted = sum(w * hat(u, t) for w, u in zip(weights, x))
        assert fitted <= sum(m * centered(p) for m, p in atoms) / scale
        assert fitted <= centered(x) / scale


if __name__ == "__main__":
    for d in range(2, 7):
        for t in (Q(1, 3), Q(2, 5)):
            check(d, t)
    print("Order-simplex meet/join, interval covers, and sector interpolation: passed "
          "(d=2,...,6; t=1/3, 2/5; exact rational arithmetic).")
