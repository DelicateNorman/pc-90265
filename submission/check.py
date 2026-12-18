"""Independent projection checks; Python 3.12, standard library only."""

from fractions import Fraction as Q
from math import factorial, comb, pi, cos, sin
from itertools import product


# Put t=r^2. A polynomial pair represents P(t) + exp(-t)*Q(t),
# allowing negative powers (which cancel to the required order at 0).
# Keys: (exponential factor: 0 or 1, integer exponent of t).
def add(p, q):
    c = dict(p)
    for k, a in q.items():
        c[k] = c.get(k, 0) + a
    return {k: v for k, v in c.items() if v}


def shift(p, n, a):
    return {(j, k + n): v * a for (j, k), v in p.items()}


def upper(n):
    # Integral of y^n exp(-y) from t to infinity.
    return {(1, k): factorial(n) // factorial(k) for k in range(n + 1)}


def lower(n):
    return add({(0, 0): factorial(n)}, shift(upper(n), 0, -1))


def angular(m, k, sign=1):
    # Formula for L_m acting on r^(m+2k), divided by r^m.
    local = shift(lower(0), k - 1, 1)
    kernel = add(shift(lower(m + k), -m, 1), upper(k))
    return add(local, shift(kernel, 0, Q(-sign, m)))


def direct(m, k):
    # Direct angular integration of the unsimplified velocity dot gradient.
    # Psi=z^(m+k)*conj(z)^k/(i*m) and x=r. For either Wirtinger
    # derivative of Psi, a numerator monomial at y=s exp(i theta)
    # has frequency j and degree d. Match the constant Fourier mode
    # in 1/(r-s exp(i h theta)) separately on both sides of r.
    a = m + k
    result = {}
    for h, j, coefficient in [(-1, m - 1, Q(a, m)), (1, m + 1, Q(-k, m))]:
        if not coefficient:
            continue
        # x term: only the inside geometric expansion has a constant.
        result = add(result, shift(lower(0), k - 1, coefficient))
        d = a + k - 1
        power = -j * h
        # y term comes with a minus. For s>r, expand as the negative
        # sum of negative powers of (s/r)*exp(i h theta).
        assert (d + power) % 2 == 0 and (-power - 1 - m) % 2 == 0
        n = (d + power) // 2
        rpow = (-power - 1 - m) // 2
        if power >= 0:
            term = shift(lower(n), rpow, -coefficient)
        else:
            term = shift(upper(n), rpow, coefficient)
        result = add(result, term)
    return result


def check_projection():
    faults = 0
    for m, k in product(range(1, 13), range(9)):
        a = angular(m, k)
        assert a == direct(m, k)
        if angular(m, k, -1) != a:
            faults += 1
        if m == 1:
            # Inner product with r: integrate t times the result in exp(-t) dt.
            assert all(i >= -1 for j, i in a)
            assert (
                sum(
                    v * Q(factorial(i + 1), (1 + j) ** (i + 2))
                    for (j, i), v in a.items()
                )
                == 0
            )
    assert faults == 108 and not angular(1, 0)
    print("108 exact direct vs angular projections; opposite sign rejected in", faults)
    print("translation projection", angular(1, 0), "first-mode range checks", 9)
    print("quadratic input, result divided by r^2:", angular(2, 0))


def check_centering():
    # Given one Gaussian sample z, the ith centered sample has conditional
    # law t_i z + sqrt(v_i)*G. For angular mode a-b>0, expand the conditional
    # expectation of the SUM and take the constant at u=1/N -> 0.
    # t_self=1-u, t_other=-u; v_i=1-u-t_i^2. The (N-1) other
    # summands have multiplier (1-u)/u and t_other^(a+b-2j).
    wrong = 0
    for a in range(1, 13):
        for b in range(a):
            constant = {}
            for j in range(b + 1):
                coefficient = comb(a, j) * comb(b, j) * factorial(j)
                if j == 0:
                    constant[a, b] = coefficient
                if a + b - 2 * j == 1:
                    key = a - j, b - j
                    constant[key] = constant.get(key, 0) - coefficient
            constant = {k: v for k, v in constant.items() if v}
            # Direct mean gradient response in complex coordinates.
            expected = {(a, b): 1}
            if a - 1 == b:
                expected[1, 0] = expected.get((1, 0), 0) - a * factorial(b)
            assert constant == {k: v for k, v in expected.items() if v}
            wrong += constant != {(a, b): 1}
    assert wrong == 12
    print("78 centered leading terms; missing correction detected", wrong, "times")


def check_angles():
    # Direct Cartesian gradient and Cartesian Biot-Savart kernel.
    maxerr = 0.0
    count = 0
    for m, k in [(1, 0), (1, 2), (2, 0), (2, 1), (3, 1), (6, 0)]:
        a = m + k
        d = m + 2 * k

        def grad(z):
            u = a * z ** (a - 1) * z.conjugate() ** k
            v = k * z**a * z.conjugate() ** (k - 1) if k else 0
            return (u + v) / (1j * m), (u - v) / m

        r = 1.125
        gx, gy = grad(complex(r))
        for ratio in [0.1, 0.8, 0.99, 1.01, 1.2, 2]:
            s = r * ratio
            if s < r:
                want = r ** (d - 2) - a / m * s ** (2 * (a - 1)) / r**m
            else:
                want = -k / m * r**m * s ** (2 * k - 2) if k else 0
            n = 4096
            total = 0j
            for step in range(n):
                phi = (step + 0.37) * 2 * pi / n
                y = s * complex(cos(phi), sin(phi))
                ux, uy = grad(y)
                vel = 1j * (r - y) / abs(r - y) ** 2
                total += (gx - ux) * vel.real + (gy - uy) * vel.imag
            maxerr = max(maxerr, abs(total / n - want) / (1 + abs(want)))
            count += 1
    assert maxerr < 1e-10
    print(count, "Cartesian angle checks, max scaled error below 1e-10")


if __name__ == "__main__":
    assert __debug__
    check_projection()
    check_centering()
    check_angles()
    print("PASS")
