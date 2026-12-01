"""Certified local Ewald comparison at FCC and BCC. Run python3 local.py."""
from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import factorial, isqrt

from flint import arb, ctx, fmpq

ctx.prec = 112
CUTOFF = 140
P_STEPS = 48
RHO = Fraction(6, 5)
RADIUS = Fraction(1, 5)


def ball(x):
    x = Fraction(x)
    return arb(fmpq(x.numerator, x.denominator))


def dot(a, b):
    return sum(i*j for i, j in zip(a, b))


def make_matrix(a, b, c, m, n, o):
    return ((a, m, n), (m, b, o), (n, o, c))


directions = [
    make_matrix(-1, -1, 2, 0, 0, 0),
    make_matrix(0, 0, 0, 1, 0, 0),
    make_matrix(0, 0, 0, 1, 1, 1),
    make_matrix(0, 0, 0, 1, 1, 0),
    make_matrix(-1, 1, 0, 1, 0, 0),
    make_matrix(-1, -1, 2, 1, 0, 0),
    make_matrix(1, -1, 0, 0, 0, 1),
    make_matrix(1, -1, 0, 0, 0, 2),
    make_matrix(1, -1, 0, 1, 0, 1),
    make_matrix(1, -1, 0, 1, 1, 1),
]
norms_sq = [sum(sum(v*v for v in row) for row in mat) for mat in directions]
# Direction values needed in each degree, and exact interpolation below.
used = {2: (0, 1), 3: (0, 2, 5), 4: (0, 1, 3, 4, 5),
        5: (0, 2, 5, 6, 7, 8, 9)}


def shell_moments(bcc):
    """Integer numerators of the signed kernel moments, by Taylor degree."""
    sums = defaultdict(lambda: {
        (k, i): [0]*k for k, dirs in used.items() for i in dirs})
    counts = defaultdict(int)
    a = isqrt(CUTOFF)
    for v in product(range(-a, a+1), repeat=3):
        q = dot(v, v)
        if not 0 < q <= CUTOFF:
            continue
        x, y, z = v
        if bcc and (x % 2 != y % 2 or x % 2 != z % 2):
            continue
        if not bcc and sum(v) % 2:
            continue
        counts[q] += 1
        for i, mat in enumerate(directions):
            w = v
            nu = []
            for _ in range(5):
                w = tuple(dot(row, w) for row in mat)
                nu.append(dot(w, v))
            h, j, l, m, n = nu
            terms = {2: (-j, h*h),
                     3: (-l, 3*h*j, -h**3),
                     4: (-m, 3*j*j+4*h*l, -6*h*h*j, h**4),
                     5: (-n, 5*h*m+10*j*l, -10*h*h*l-15*h*j*j,
                         10*h**3*j, -h**5)}
            for k in used:
                if i in used[k]:
                    total = sums[q][k, i]
                    for s, c in enumerate(terms[k]):
                        total[s] += c
    return counts, {q: {ki: [ball(Fraction(c, factorial(ki[0])*q**j))
                             for j, c in enumerate(raw, 1)]
                        for ki, raw in moments.items()}
                    for q, moments in sums.items()}


def gamma_moments(lam, exponent):
    """Integrals of t^(exponent-1) (lam*t)^j exp(-lam*t), j=1,...,5."""
    a = ball(exponent)
    decay = (-lam).exp()
    moment = lam**(-a)*lam.gamma_upper(a+1)
    values = [moment]
    for j in range(1, 5):
        moment = (a+j)*moment+lam**j*decay
        values.append(moment)
    return values


def interpolate(vals):
    # Physical invariant coordinates use a_i=S_ii, b_i=S_jk opposite a_i.
    # d=sum a_i^2, o=2 sum b_i^2. Recover polynomial coefficients.
    D = vals[2, 0]/6
    O = vals[2, 1]/2
    A = vals[3, 0]/6
    B = vals[3, 2]
    C = (vals[3, 5]-6*A)/2
    I = vals[4, 0]/36
    # Off12: 4K+L, off12+off13: 16K+2L.
    K = (vals[4, 3]-2*vals[4, 1])/8
    L = vals[4, 1]-4*K
    # diag(-1,1,0)+off12 has do=4, mixed opposite square=0.
    J = (vals[4, 4]-4*I-4*K-L)/4
    # diag(-1,-1,2)+off12 has do=12, mixed opposite square=4.
    M = (vals[4, 5]-36*I-12*J-4*K-L)/4
    z0, z1, z2, z3, z4, z5, z6 = [vals[5, i] for i in used[5]]
    # d*sum a³, o*sum a³, d*sum a_i*b_i², d*prod b_i,
    # o*sum a_i*b_i², sum a_i*b_i^4, o*prod b_i.
    e0 = z0/36
    e1 = -z0/12+z2/12-11*z3/18+z4/36
    e2 = 2*z3/3-z4/24
    e3 = (z6-z1)/2
    e4 = (z5-z3)/2
    e5 = 2*z3/3+z4/12-z5
    e6 = z1/6
    return (D, O), (A, B, C), (I, J, K, L, M), (e0, e1, e2, e3, e4, e5, e6)


def invariant_values(mat):
    a = [mat[i][i] for i in range(3)]
    b = [mat[1][2], mat[0][2], mat[0][1]]
    d = sum(x*x for x in a)
    o = 2*sum(x*x for x in b)
    A = sum(x**3 for x in a)
    B = b[0]*b[1]*b[2]
    C = sum(x*y*y for x, y in zip(a, b))
    L = sum(y**4 for y in b)
    N = sum(x*x*y*y for x, y in zip(a, b))
    V = sum(x*y**4 for x, y in zip(a, b))
    return {2: (d, o), 3: (A, B, C), 4: (d*d, d*o, o*o, L, N),
            5: (d*A, o*A, d*C, d*B, o*C, V, o*B)}


def check_interpolation():
    # Apply the actual interpolation formulas to every basis polynomial.
    # Every recovered coordinate must be the exact corresponding Kronecker delta.
    evaluations = [invariant_values(mat) for mat in directions]
    for degree, indices in used.items():
        for column in range(len(indices)):
            values = {(k, i): Fraction(evaluations[i][k][column] if k==degree else 0)
                      for k, ids in used.items() for i in ids}
            actual = interpolate(values)
            expected = tuple(tuple(int(k==degree and j==column) for j in range(len(ids)))
                             for k, ids in used.items())
            assert actual == expected, (degree, column, actual)


def calculate():
    check_interpolation()
    c = (arb(2)/3).sqrt()
    rho = ball(RHO)
    assert rho*c < 1
    lower_real_part = (-rho*c).exp()
    first = CUTOFF+1
    assert arb.pi()*arb(2)**(-arb(4)/3)*lower_real_part > ball(Fraction(9, 20))
    # Count <=27n².  Integral in t <=3 exp(-9n/20)/n.
    assert ball(Fraction(9*first, 20))-ball(Fraction(1, 2)) > arb(first)/3
    assert arb(first+1)/first*(-ball(Fraction(9, 20))).exp() < ball(Fraction(2, 3))
    one_tail = 243*first*(-ball(Fraction(9*first, 20))).exp()
    step = Fraction(3, 4*P_STEPS)
    end = 2*P_STEPS
    points = [j*step for j in range(end+1)]
    records = []
    mass = 2*one_tail
    for bcc in (False, True):
        counts, shells = shell_moments(bcc)
        scale = arb.pi()*arb(2)**(-arb(4 if bcc else 2)/3)
        partial = [{(k, i): arb(0) for k, dirs in used.items() for i in dirs}
                   for _ in range(end)]
        for q, moments in shells.items():
            lam = q*scale
            damped = lam*lower_real_part
            mass += counts[q]*damped**(-arb(3)/2)*damped.gamma_upper(arb(3)/2)
            endpoints = [gamma_moments(lam, s) for s in points]
            for j in range(end):
                intervals = [a.union(b) for a, b in zip(endpoints[j], endpoints[j+1])]
                for ki, coeff in moments.items():
                    partial[j][ki] += dot(coeff, intervals)
        for cell in partial:
            for (k, i), val in cell.items():
                tail = one_tail*arb(norms_sq[i]).sqrt()**k/rho**k
                cell[k, i] = val + (-tail).union(tail)
        records.append(partial)
    print("Full complex-circle mass bound", mass)
    R = ball(RADIUS)
    for center in (0, 1):
        worst = None
        for j in range(P_STEPS, end):
            a = records[center][j]
            b = records[1-center][end-j-1]
            vals = {key: val + (-1)**key[0]*b[key] for key, val in a.items()}
            ((D, O), (A, B, C), (I, J, K, L, M),
             (e0, e1, e2, e3, e4, e5, e6)) = interpolate(vals)
            neg = lambda x: x.min(arb(0))
            Ic = I.lower()
            cubic_diag = abs(A)/arb(6).sqrt()
            assert Ic > 0
            assert cubic_diag > 2*R*Ic
            diag = D-R*cubic_diag+R**2*Ic-R**3*abs(e0)/arb(6).sqrt()
            off = O-R*(abs(B)/arb(6).sqrt()**3+c*abs(C)/2)
            off += R**2*(neg(J)+neg(K)+neg(L)/4+neg(M)/3-Ic)
            off -= R**3*(abs(e1)/arb(6).sqrt()+c*(abs(e2)+abs(e4))/2
                         +c*abs(e5)/4+(abs(e3)+abs(e6))/arb(6).sqrt()**3)
            remainder = mass * R**4 / (rho**6 * (1-R/rho))
            bound = diag.min(off)-remainder
            worst = bound if worst is None else worst.min(bound)
        print(("BCC" if center else "FCC"), "radius", RADIUS,
              "uniform quadratic coefficient lower bound", worst.lower())
        assert worst > ball(Fraction(24, 100000) if center else Fraction(38, 10000))


if __name__ == "__main__":
    calculate()
