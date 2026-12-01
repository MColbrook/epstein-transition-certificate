"""Generate the finite Ewald-kernel table for the five-dimensional cover."""

import sys

import numpy as np
from flint import arb, ctx


DEGREE = 16
SCALE = 8192
MAX_Q = 10
ORDER = 40


def rounded(value):
    candidate = float(value.mid())
    if not (abs(value - arb(candidate)) <= abs(value) * arb(2) ** -51):
        raise ArithmeticError("Quadrature input has insufficient precision")
    return candidate


def check_error_constants():
    # These inequalities are used in the unrestricted-complex-disk estimate
    # and in the fixed-order positive-sum roundoff estimate in docs/kernels.md.
    ratio = arb(4) / 9
    quadrature = 30 * 10**5 * ratio**80 / (1-ratio)
    u, delta = arb(2)**-53, arb(2)**-51
    roundoff = (1+delta)**18 * (1+u)**178 - 1
    integrand_bound = (arb(8)/3) * (21*arb.pi()) * (3*arb("4.62")/4).exp()
    if not (arb(21).log()+arb.pi()/2 < arb("4.62")
            and integrand_bound < 10**5 and quadrature < arb("3.62e-22")
            and roundoff < arb("2.78e-14")
            and (-160*arb.pi()).exp() > arb(2)**-726):
        raise ArithmeticError("Analytic kernel error inequalities failed")
    # Test tie-to-even and a positive increment strictly above half an ulp.
    one = np.ones(2, dtype=np.float64)
    tests = one + np.array([2.0**-53, 3*2.0**-54], dtype=np.float64)
    if not np.array_equal(tests, [1., 1. + 2.0**-52]):
        raise ArithmeticError("Expected binary64 round-to-nearest")


def main(output):
    ctx.prec = 150
    check_error_constants()
    count = MAX_Q * SCALE + 1
    rows = []
    factors = []
    for left in (1, 2, 4, 8):
        for k in range(ORDER):
            root, weight = arb.legendre_p_root(ORDER, k, weight=True)
            t = left * (3 + root) / 2
            weight = weight * left / 2
            log_factor = 3 * t.log() / 4
            # Evaluate exp(-pi*q*t) using the binary expansion of the grid index.
            factors.append([rounded((-arb.pi() * t * (2**bit) / SCALE).exp())
                            for bit in range((count - 1).bit_length())])
            values = []
            for dual in (False, True):
                for index in range(DEGREE + 1):
                    order = DEGREE - index if dual else index
                    term = arb(1)
                    total = term
                    for j in range(1, order + 1):
                        term *= log_factor * (order - j + 1) / ((DEGREE - j + 1) * j)
                        total += term
                    base = weight * total * (1/t if dual else t ** (-arb(1)/4))
                    values.extend([rounded(base), rounded(base * arb.pi() * t)])
            rows.append(values)
    rows = np.array(rows, dtype=np.float64)
    factors = np.array(factors, dtype=np.float64)
    if np.finfo(np.float64).nmant != 52 or not np.all((rows > 2.0**-40) & (rows < 2.0**12)):
        raise ArithmeticError("Floating-point format or quadrature weights out of range")
    with open(output, "wb") as out:
        for start in range(0, count, 2048):
            grid = np.arange(start, min(start + 2048, count))
            values = np.ones((len(grid), len(rows)))
            for bit in range(factors.shape[1]):
                values[grid & (1 << bit) != 0] *= factors[:, bit]
            # Fix the positive dot-product order for the forward error proof.
            # Separate NumPy ufuncs implement one binary64 multiply and add.
            sums = np.zeros((len(grid), rows.shape[1]), dtype=np.float64)
            for node, row in enumerate(rows):
                sums += values[:, node, None] * row
            sums.astype("<f8").tofile(out)


if __name__ == "__main__":
    main(sys.argv[1])
