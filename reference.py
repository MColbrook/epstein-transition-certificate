"""FCC Bernstein bounds, the FCC/BCC energy difference and the short-vector bound.

Run python3 reference.py for 17 plain decimal upper bounds on stdout.
The proof checks and their margins go to stderr. Requires python-flint.
"""

from collections import Counter
from itertools import product
from math import comb, factorial
import sys

from flint import arb, ctx


DEGREE = 16
BOX = 8
SCALE = 10**18
N_QUAD = 32


def shell_counts(dual):
    out = Counter()
    for v in product(range(-BOX, BOX + 1), repeat=3):
        same_parity = v[0] % 2 == v[1] % 2 == v[2] % 2
        allowed = same_parity if dual else (sum(v) % 2 == 0)
        if allowed and any(v):
            out[sum(x * x for x in v)] += 1
    return out


def theta_reduced(t, frequencies):
    return sum(n * (-t * a).exp() for a, n in frequencies)


def fraction(n, d):
    return arb(n) / d


def beta_factors(index):
    return [fraction(comb(index, j), comb(DEGREE, j) * factorial(j))
            for j in range(index + 1)]


def positive_polynomial(factors, x):
    out = arb(0)
    for coef in reversed(factors):
        out = out * x + coef
    return out


def gauss_coefficients():
    frequencies = []
    pi = arb.pi()
    for dual in (False, True):
        a = pi * arb(2)**fraction(-4 if dual else -2, 3)
        frequencies.append([(a * m, n) for m, n in shell_counts(dual).items()])
    factors = [beta_factors(j) for j in range(DEGREE + 1)]
    roots = [arb.legendre_p_root(N_QUAD, j, weight=True) for j in range(N_QUAD)]
    out = [arb(0) for _ in factors]
    odd = [arb(0) for _ in range(8)]
    for left in (1, 2, 4, 8):
        for root, weight in roots:
            t = left * (3 + root) / 2
            dx = left * weight / 2
            ax = fraction(3, 4) * t.log()
            fcc = theta_reduced(t, frequencies[0])
            bcc = theta_reduced(t, frequencies[1])
            f = dx * t**fraction(-1, 4) * fcc
            b = dx / t * bcc
            polynomials = [positive_polynomial(terms, ax) for terms in factors]
            for j in range(DEGREE + 1):
                out[j] += f * polynomials[j] + b * polynomials[DEGREE - j]
            signed_weight = 2 * dx * t**fraction(-1, 4) * (bcc - fcc)
            for j in range(8):
                order = 2 * j + 1
                odd[j] += signed_weight * ax**order / factorial(order)
    return out, odd


def reference_errors():
    # Degree-63 Chebyshev approximation on the ellipse of parameter 3.
    quadrature = fraction(4 * 15 * 10**4, 3**64) / (1 - fraction(1, 3))
    # Both lattice rates exceed 1 times |m|^2. Union over coordinates.
    h = 1 + 2 / (arb(1).exp() - 1)
    spatial = 2 * 15 * 4 * 3 * h**2 * 2 * arb(-81).exp() / (1 - arb(-19).exp())
    # Every nonzero vector of either lattice has rate > 7/2.
    alpha = fraction(7, 2)
    scale = 2 * h**3 * (-15 * alpha).exp() * (16 / alpha + 1 / alpha**2)
    taylor = arb(0)
    for j in range(120):
        left = 1 + fraction(j, 8)
        right = left + fraction(1, 8)
        z = fraction(3, 4) * right.log()
        taylor += (fraction(1, 8) * 2 * h**3 * (-alpha * (left - 1)).exp()
                   * z.exp() * z**17 / factorial(17))
    return quadrature, spatial, scale, taylor


def upward(value):
    result = (value.upper() * SCALE).ceil().unique_fmpz()
    if result is None:
        raise ArithmeticError("ambiguous upward rounding")
    return int(result)


def sci(x):
    return x.str(8)


def energy_kernel(q, p):
    a = arb.pi() * q
    return a.gamma_upper(p) / a**p


def check_pair_gap(odd, errors):
    quadrature, spatial, _, taylor = errors
    h = 1 + 2 / (arb(1).exp() - 1)
    alpha = fraction(7, 2)
    scale = (4 * h**3 * (-15 * alpha).exp()
             * (16**2 / alpha + 32 / alpha**2 + 2 / alpha**3))
    error = 8 * quadrature + 5 * spatial + scale + 2 * taylor
    assert all(value > 0 for value in odd)
    gap = odd[0] - error
    assert arb("0.00053598888115652") < odd[0] < arb("0.00053598888115653")
    assert gap > arb("0.00053598888115")
    assert odd[0] + error < arb("0.00053598888117")
    print("Normalized right derivative at FCC/BCC crossing in",
          (odd[0]-error).union(odd[0]+error).str(20), file=sys.stderr)
    print("BCC-FCC difference divided by z: lower bound", sci(gap.lower()),
          "error", sci(error), file=sys.stderr)


def check_short_vector_bound(coeffs):
    left_ref, right_ref = fraction(coeffs[0], SCALE), fraction(coeffs[-1], SCALE)
    p0 = fraction(3, 4)
    d = fraction(659949, 10**6)
    elementary = 2 * energy_kernel(d, p0) - left_ref
    slope = (-2 * arb.pi() * d).exp() * arb(2)**fraction(-1, 4) * fraction(3, 2).log()
    assert elementary > arb("1.8610e-7") and slope > (right_ref - left_ref) / p0
    print("shortest-pair cusp d <=", d, "endpoint margin", sci(elementary), file=sys.stderr)


def main():
    ctx.prec = 192
    values, odd = gauss_coefficients()
    errors = reference_errors()
    for name, x in zip(("Gauss", "space", "scale", "Taylor"), errors):
        print(name, sci(x), file=sys.stderr)
    error = sum(errors)
    limits = ("2.63e-25", "2.24e-32", "1.50e-21", "2.77e-17")
    assert all(value < arb(limit) for value, limit in zip(errors, limits))
    upper = [upward(v + error) for v in values]
    # The finite Taylor integral is a lower bound for the energy.
    # Its coefficient differs from the Gauss sum by at most errors[0].
    for numerator, gauss_sum in zip(upper, values):
        assert fraction(numerator, SCALE) - gauss_sum + errors[0] < arb("3e-17")
    for n in upper:
        print(f"{n // SCALE}.{n % SCALE:018d}")
    check_pair_gap(odd, errors)
    check_short_vector_bound(upper)


if __name__ == "__main__":
    main()
