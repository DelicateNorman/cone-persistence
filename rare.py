"""Exact rare-step example: polynomial, moments, and the separation."""

from itertools import product
from fractions import Fraction as F
import sympy as s


def harmonic():
    x, y = s.symbols("x y")

    def D(a, b):
        return a * b * (a * a - b * b)

    assert (
        s.expand(
            sum(D(x + i, y + j) for i, j in product(range(-2, 3), repeat=2))
            - 25 * D(x, y)
        )
        == 0
    )
    assert all(
        1 + j + 4 > 0 and 1 + i - j + 4 > 0 for i, j in product(range(-2, 3), repeat=2)
    )
    # A = I/sqrt(2); integral of sin^2(4 angle) = pi/8.
    upper = F(D(10, 5) * D(2, 1), 24)
    lower = 4096 * (1 - F(40, 256))
    assert lower == 3456 and upper == F(1875, 2) and lower > upper
    print("uniform-step harmonicity; upper", upper, "rare-atom lower", lower)


def laws():
    z = s.symbols("z", positive=True)  # z=1/j

    def terms(x, y):
        return s.Matrix([1, x, y, x * x, x * y, y * y])

    sites = [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1), (1, 1)]
    basis = s.Matrix.hstack(*(terms(*u) for u in sites))
    assert abs(basis.det()) == 4
    points = list(product(range(-2, 3), repeat=2))
    baseline = sum((terms(*u) for u in points), s.zeros(6, 1)) / 25
    target = terms(2 * z, z) + s.Matrix([0, 0, 0, 2, 0, 2])
    distant = (512 / z, 256 / z)
    atom = 4096 * z**4
    changes = (basis.inv() * (target - baseline - atom * terms(*distant))).expand()
    assert all(t.subs(z, 0) == 0 for t in changes)
    for t in changes:
        poly = s.Poly(t, z)
        assert sum(
            abs(a) * s.Rational(1, 10**6) ** k for (k,), a in poly.terms()
        ) < s.Rational(1, 25)
    weights = {u: s.Rational(1, 25) for u in points}
    for site, d in zip(sites, changes):
        weights[site] += d
    weights[distant] = atom
    actual = sum(
        (weight * terms(*point) for point, weight in weights.items()), s.zeros(6, 1)
    )
    assert (actual - target).expand().is_zero_matrix
    assert (
        s.simplify(atom * (distant[0] ** 2 + distant[1] ** 2) ** 2)
        == 4096 * 256**4 * 25
    )
    print(
        "mass, mean, covariance, nonvanishing fourth-moment tail; positive weights for j >= 10^6"
    )
    for i in range(6):
        alt = changes.copy()
        alt[i] += z**4
        assert not (basis * (alt - changes)).expand().is_zero_matrix
    print("detected six altered local weights")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    harmonic()
    laws()
