"""Independent finite calculations for the half-plane and wedge."""

from fractions import Fraction as F
from itertools import product, permutations
import sympy as s
import mpmath as mp


def flat():
    mp.mp.dps = 160
    for k in [5, 35, 100]:
        a = mp.mpf(10) ** (-k)
        q = (1 - a) / (2 + a)
        r = (q + mp.sqrt(q * q + 4 * q)) / 2
        t = q - r
        A = r * (1 - t) / (r - t)

        def surv(x):
            return 1 - A * r**x - (1 - A) * t**x

        assert max(abs(surv(x)) for x in [0, -1]) < mp.mpf("1e-145")
        errors = []
        for x in range(1, 9):
            check = ((2 + a) * surv(x + 1) + (1 - a) * surv(x - 2)) / 3
            assert abs(check - surv(x)) < mp.mpf("1e-145")
            main = x + (1 - (-mp.mpf(1) / 2) ** x) / 3
            errors.append(abs(surv(x) / a / main - 1))
        assert max(errors) < max(a * 9, mp.mpf("1e-54"))
        print("flat exponent", k, "largest relative error", mp.nstr(max(errors), 6))
    # Independent gambler's-ruin interval [1,N-1], zero drift.
    N = 24
    L = 3 * s.eye(N - 1)
    for x in range(1, N):
        for y, c in ((x + 1, 2), (x - 2, 1)):
            if 1 <= y < N:
                L[x - 1, y - 1] -= c
    r = s.zeros(N - 1, 1)
    r[-1] = 2

    def V(k):
        return k + (1 - (-s.Rational(1, 2)) ** k) / 3

    assert L.inv() * r == s.Matrix([V(i) / V(N) for i in range(1, N)])
    print("23-state rational absorption system; overshoot term verified")


def D(x):
    a, b = x
    return a * b * (a * a - b * b)


def signed(x, z):
    v = F(0)
    for i, j in permutations(range(2)):
        for a, b in product([-1, 1], repeat=2):
            v += (j - i) * a * b * z[0] ** (a * x[i] - x[0]) * z[1] ** (b * x[j] - x[1])
    return v


def wedge():
    t = s.Symbol("t")
    assert s.integrate(s.sin(4 * t) ** 2, (t, 0, s.pi / 4)) == s.pi / 8
    assert s.simplify(
        2 ** (-s.Integer(3)) * s.pi / s.gamma(5) * 16**2 * 8 / s.pi
    ) == s.Rational(32, 3)
    for n in (100, 10000, 1000000):
        u = F(1, n)
        for v in (u / 3, u - u**9, u**9):
            z = 1 + u, 1 + v
            x = (5, 2)
            p = signed(x, z)
            assert p > 0 and signed((2, 2), z) == 0 and signed((3, 0), z) == 0
            q = sum(a + 1 / a for a in z)
            assert (
                p
                == sum(
                    z[i] ** a * signed(tuple(x[j] + a * (i == j) for j in range(2)), z)
                    for i in range(2)
                    for a in [-1, 1]
                )
                / q
            )
            m = [(a - 1 / a) / q for a in z]
            main = F(32, 3) * D(m) * D(x)
            ratio = p / main
            assert abs(ratio - 1) < 9 * u
            print("wedge", n, float(m[1]), "ratio", float(ratio))
            assert abs(p / (main * 2) - 1) > F(1, 3)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    flat()
    wedge()
