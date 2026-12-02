"""Verify the rational constants of (S3) and (S4) in paper/spike-limit.tex."""

from fractions import Fraction as F
from math import prod

from localization import cross, dot, subtract


def check():
    vertices = ((0, 0, 0), (0, 0, 1), (0, 1, 1), (2, 2, 2))
    weights = (F(1, 5), F(1, 10), F(3, 10), F(2, 5))
    z = tuple(dot(weights, column) for column in zip(*vertices))
    deviations = tuple(
        sum(p * abs(v[j] - z[j]) for p, v in zip(weights, vertices))
        for j in range(3)
    )
    assert deviations == (F(24, 25), F(18, 25), F(16, 25))
    a, b, c, d = vertices
    volume_times_six = abs(dot(subtract(b, a), cross(subtract(c, a), subtract(d, a))))
    assert volume_times_six == 2

    ordinary_integral = volume_times_six * 4**4 * prod(weights) / 3**3
    separable_integral = 8 * prod(deviations)
    assert ordinary_integral == F(256, 5625)
    assert separable_integral / ordinary_integral == F(1944, 25)
    witness_integral = F(1, 2400)  # Derived in paper/pointwise-obstruction.tex.
    radius = F(2, 15)
    max_vertex_cost = 3 / min(weights)
    assert max_vertex_cost * radius == 4
    assert 3 * radius**4 * witness_integral / ordinary_integral == F(1, 115200)

    epsilon = F(1, 10**6)
    beta_lower = F(1, 100)
    # Use e < 3 in the upper bound for the normalizer and both lower bounds.
    normalizer_upper = 108
    assert 3**3 * separable_integral < normalizer_upper
    assert 24 * (beta_lower + 3 * epsilon) / min(weights) < 3
    assert F(24**3, 3 * 3**3) > normalizer_upper
    assert (3 + 3 * epsilon) / min(weights) < 31
    radius = F(1, 8)
    assert 31 * radius < 4
    finite_lower = beta_lower * radius**4 * witness_integral / (3**4 * normalizer_upper)
    assert finite_lower == F(1, 8599633920000) > F(1, 10**13)
    print("S3: limiting bounds log(1 + exp(-4)/115200) and log(1944/25).")
    print("S4: finite-sample log-likelihood gap exceeds 1/8599633920000 per observation.")


if __name__ == "__main__":
    check()
