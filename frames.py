"""Compute the FCC and BCC Gram matrices and enclose their binary64 entries.

The two output rows are FCC then BCC. Each has the six entries of the unit-covolume Gram matrix R_K followed
by the six entries of its inverse, both in the order 00,11,22,01,02,12.
Run with python3 frames.py, optionally supplying a text output path.
"""

import argparse
from pathlib import Path

from flint import arb, ctx


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def determinant(u, v, w):
    return sum(u[i] * (v[(i + 1) % 3] * w[(i + 2) % 3]
                       - v[(i + 2) % 3] * w[(i + 1) % 3]) for i in range(3))


def certified_text(value):
    candidate = float(value.mid())
    numerator, denominator = candidate.as_integer_ratio()
    dyadic = arb(numerator) / denominator
    decimal = repr(candidate)
    tolerance = arb(5) / 10**14
    if not (abs(value - dyadic) < tolerance and abs(value - arb(decimal)) < tolerance):
        raise ArithmeticError("Matrix entry failed the absolute-error bound")
    return decimal


def frame_rows():
    ctx.prec = 192
    # The inner triples are basis columns before covolume normalisation.
    bases = (
        (2, ((1, 1, 0), (1, 0, 1), (0, 1, 1))),
        (4, ((1, 1, 1), (1, 1, -1), (2, 0, 0))),
    )
    for covolume, columns in bases:
        if covolume == 2:
            lattice_columns = all(sum(v) % 2 == 0 for v in columns)
        else:
            lattice_columns = all(x % 2 == y % 2 == z % 2 for x, y, z in columns)
        if not lattice_columns or abs(determinant(*columns)) != covolume:
            raise ArithmeticError("Invalid lattice basis")
        u, v, w = columns
        gram = (dot(u, u), dot(v, v), dot(w, w), dot(u, v), dot(u, w), dot(v, w))
        a, b, c, d, e, f = gram
        adjugate = (b*c - f*f, a*c - e*e, a*b - d*d,
                    e*f - c*d, d*f - b*e, d*e - a*f)
        scale = arb(covolume**2).root(3)
        direct = [entry / scale for entry in gram]
        inverse = [entry * scale / covolume**2 for entry in adjugate]
        yield " ".join(certified_text(entry) for entry in direct + inverse)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", nargs="?", type=Path)
    output = parser.parse_args().output
    result = "\n".join(frame_rows()) + "\n"
    if output is None:
        print(result, end="")
    else:
        with output.open("w", encoding="ascii", newline="\n") as stream:
            stream.write(result)
