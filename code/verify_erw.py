#!/usr/bin/env python3
"""Enclosures for the six examples in the excited random walk paper.

Run with Python 3.9 or later, standard library only. No input files.
Steps leading to a certificate use integers and fractions. In the exit
problem, floating point proposes two vectors. We check both independently
against the true transition law by interval arithmetic.

The program prints outward-rounded bounds and tests containment in the
paper's decimal intervals. For row 6 the solve error refers only to the
first component of the lower-exit vector. The interval also includes the
possibility of a return after crossing the upper boundary.
"""
from fractions import Fraction as F
from itertools import product
from math import comb, ceil, factorial

if not __debug__:
    raise SystemExit('Run without -O. The assertions are part of the proof.')

BITS = 144
UNIT = 1 << BITS
ZERO = (0, 0)
ONE = (UNIT, UNIT)


def enclose(x):
    """[a,b] represents the closed interval [a/UNIT,b/UNIT]."""
    v = x.numerator * UNIT
    d = x.denominator
    return v // d, -((-v) // d)


def multiply(x, y):
    a, b = x
    c, d = y
    if a >= 0 and c >= 0:
        return a*c // UNIT, -((-b*d) // UNIT)
    p = a*c, a*d, b*c, b*d
    return min(p) // UNIT, -((-max(p)) // UNIT)


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def mul_series(a, b):
    """Convolution modulo z**M, with outward rounding."""
    m = len(a)
    assert len(b) == m
    out = [ZERO] * m
    for i, ai in enumerate(a):
        for j in range(m-i):
            out[i+j] = add(out[i+j], multiply(ai, b[j]))
    return out


def lincomb(coeffs, vectors):
    assert len(coeffs) == len(vectors)
    result = [ZERO] * len(vectors[0])
    for c, v in zip(coeffs, vectors):
        if c != ZERO:
            for j, a in enumerate(v):
                result[j] = add(result[j], multiply(c, a))
    return result


def coefficients(law):
    """Enumerate all arrow words, including their common random stack."""
    m = len(law[0][1])
    assert all(len(s) == m and w > 0 and all(0 < p < 1 for p in s)
               for w, s in law)
    assert sum(w for w, stack in law) == 1
    a = [F(0)] * (m+1)
    d = [[F(0)] * m for _ in range(m)]
    p1 = sum(w*s[0] for w, s in law)
    for word in product((0, 1), repeat=m):
        weight = F(0)
        for w, stack in law:
            for bit, p in zip(word, stack):
                w *= p if bit else 1-p
            weight += w
        successes = sum(word)
        failures = m - successes
        # a(u) averages (1-u)^successes (1+u)^failures.
        for i in range(successes+1):
            for j in range(failures+1):
                a[i+j] += weight*(-1)**i*comb(successes, i)*comb(failures, j)
        k = 0
        for position, bit in enumerate(word):
            if bit:
                continue
            k += 1
            if k == m:
                break
            d[k][position-k+1] += weight
            for i in range(failures-k+1):
                d[k][successes+i] -= weight*comb(failures-k, i)*(-1)**i*2**(failures-k-i)
    assert a[0] == 1 and all(sum(row) == 0 for row in d)
    delta = -a[1]
    assert delta == sum(w*sum(2*p-1 for p in s) for w, s in law) > 1
    return p1, a, d


def residuals(a):
    m = len(a)-1
    delta = -a[1]
    c = 1/(delta-1)
    res, base = [], []
    for k in range(m):
        shift = (-k-c*(delta-a[2]))/delta
        # R_k = (1-u)^k + c*(a-1)/u + c*a + shift*(a-1).
        r = [F((-1)**i * comb(k, i)) + (c*a[i+1] if i < m else 0)
             + c*a[i] + shift*(a[i]-(i == 0)) for i in range(m+1)]
        assert r[:2] == [0, 0]
        base.append([c+shift] + [c]*(m-1))
        res.append(r)
    return base, res


def power_upper(x, exponent):
    """Upper endpoint for x**(p/q), verified by integer powers."""
    assert 0 < x <= 1 and exponent > 0
    p, q = exponent.numerator, exponent.denominator
    left, right = 0, UNIT
    rhs, factor = UNIT**q * x.numerator**p, x.denominator**p
    while right - left > 1:
        j = (left+right)//2
        if j**q * factor >= rhs:
            right = j
        else:
            left = j
    assert left**q * factor < rhs <= right**q * factor
    return F(right, UNIT)


def tail_factor(a, n):
    """Upper bound for C / ((1+delta)*(n-1)**(1+delta))."""
    m = len(a)-1
    delta = -a[1]
    width = 2*delta + sum(map(abs, a[2:]))
    L = max(2, ceil(delta), 1+ceil(width))
    assert n > L
    lead = F(1)
    for i in range(L):
        t, v = F(1, i+1), F(3, 3*i+2)
        lead *= abs(sum(c*t**j for j, c in enumerate(a))) + t*v*sum(
            j*abs(a[j])*v**(j-1) for j in range(1, m+1))
    x = width/(L-1)
    assert 0 <= x <= 1
    # After term 24 the ratio is at most x/26, starting at term 25.
    exp_up = sum(x**i / factorial(i) for i in range(25)) + x**25/factorial(25)/(1-x/26)
    return lead * power_upper(F(L, n-1), delta) * exp_up / ((1+delta)*(n-1))


def sum_series(a, n):
    m = len(a)-1
    base, res = residuals(a)
    tail = tail_factor(a, n)
    aa = [enclose(c) for c in a]
    rr = [[enclose(c) for c in row] for row in res]
    b = [[enclose(c) for c in row] for row in base]
    w = [ONE] + [ZERO]*(m-1)
    for step in range(n):
        # u = (1-z)/(step+1-step*z).  Truncation here is exact
        # for the first m coefficients under addition and multiplication.
        u = [enclose(F(1, step+1))]
        for j in range(1, m):
            u.append(enclose(F(-step**(j-1), (step+1)**(j+1))))
        wu = [w]
        for j in range(m):
            wu.append(mul_series(wu[-1], u))
        for k in range(m):
            correction = lincomb(rr[k][2:], wu[2:])
            b[k] = [add(x, y) for x, y in zip(b[k], correction)]
        w = lincomb(aa, wu)
    mid, err = [], []
    for k, row in enumerate(b):
        assert all(l <= h for l, h in row)
        mid.append([F(l+h, 2*UNIT) for l, h in row])
        err.append([F(h-l, 2*UNIT) + tail*2**j*sum(map(abs, res[k]))
                    for j, (l, h) in enumerate(row)])
    return mid, err


def inverse(a):
    m = len(a)
    ident = [[F(i == j) for j in range(m)] for i in range(m)]
    b = [row[:] + e for row, e in zip(a, ident)]
    for j in range(m):
        p = next(i for i in range(j, m) if b[i][j])
        b[j], b[p] = b[p], b[j]
        b[j] = [x/b[j][j] for x in b[j]]
        for i in range(m):
            if i != j:
                b[i] = [x-b[i][j]*y for x, y in zip(b[i], b[j])]
    out = [row[m:] for row in b]
    assert [[sum(row[k]*out[k][j] for k in range(m)) for j in range(m)]
            for row in a] == ident
    assert [[sum(row[k]*a[k][j] for k in range(m)) for j in range(m)]
            for row in out] == ident
    return out


def bounded(law, n):
    p1, a, d = coefficients(law)
    b, err = sum_series(a, n)
    m = len(b)
    mat = [b[0][:]]
    row_bounds = [sum(err[0])]
    for k in range(1, m):
        mat.append([F(k == j) - sum(d[k][i]*b[i][j] for i in range(m)) for j in range(m)])
        row_bounds.append(sum(abs(d[k][i])*sum(err[i]) for i in range(m)))
    inv = inverse(mat)
    rho = max(sum(map(abs, row)) for row in inv) * max(row_bounds)
    assert 0 <= rho < F(1, 10)
    sol = [row[0] for row in inv]
    delta_sol = rho/(1-rho)*max(map(abs, sol))
    value = p1*(1-sum(x*y for x, y in zip(b[1], sol)))
    radius = p1*sum(abs(b[1][j])*delta_sol + err[1][j]*(abs(sol[j])+delta_sol) for j in range(m))
    return value-radius, value+radius, radius


def transition(K):
    """Row k, column j gives P(S_k=j), for k=1..K-1 and j=0..K-1."""
    p = [[ZERO]*K for _ in range(K-1)]
    count = [ONE] + [ZERO]*(K-1)
    for t in range(1, 2*K-1):
        prob = F(9,10) if t <= 5 else (1+F(1,(t-4)*(t-3)))/2
        pr, ql = enclose(prob), enclose(1-prob)
        following = [ZERO]*K
        for j in range(min(t, K)):
            left = multiply(count[j], ql)
            k = t-j
            if 1 <= k < K:
                p[k-1][j] = left
            following[j] = add(following[j], left)
            if j+1 < K:
                following[j+1] = multiply(count[j], pr)
        count = following
    return p


def propose(p):
    """Untrusted Gaussian elimination. Only the two checked vectors matter."""
    n = len(p)
    a = [[float(i == j)-(l+h)/(2*UNIT) for j, (l, h) in enumerate(row[1:])]
         for i, row in enumerate(p)]
    for k, pivot in enumerate(a):
        for i in range(k+1, n):
            row = a[i]
            ratio = row[k]/pivot[k]
            row[k] = ratio
            for j in range(k+1, n):
                row[j] -= ratio*pivot[j]

    def solve(b):
        v = b[:]
        for i, row in enumerate(a):
            v[i] -= sum(row[j]*v[j] for j in range(i))
        for i in reversed(range(n)):
            v[i] = (v[i]-sum(a[i][j]*v[j] for j in range(i+1,n))) / a[i][i]
        return [round(x*UNIT) for x in v]

    # Use the lower-exit vector z: (I-P_int) z = p_0. No subtraction
    # of nearly equal probabilities is needed to form the right hand side.
    z = solve([(row[0][0]+row[0][1])/(2*UNIT) for row in p])
    y = solve([2.0]*n)
    # One step of refinement. Both solves use the same factors.
    r = [((row[0][0]+row[0][1])*UNIT + sum((l+h)*x for (l,h), x in zip(row[1:], z))
          - 2*UNIT*z[i])/(2*UNIT**2) for i, row in enumerate(p)]
    dz = solve(r)
    return [x+u for x, u in zip(z, dz)], y


def super_check(p, K):
    """f is decreasing. A value at K bounds the whole unobserved tail."""
    def f(j):
        return F(2, (j+1)*(j+2)*(j+3))
    assert len(p) == K-1
    for k in range(1, 5):
        # E f(S_k) <= f(K) + sum_{j<K} P(S_k=j)(f(j)-f(K)).
        upper = f(K) + sum(F(hi, UNIT)*(f(j)-f(K))
                           for j, (_, hi) in enumerate(p[k-1]))
        assert upper <= f(k)
    return f(K)/f(0)


def exit_enclosure(K):
    p = transition(K)
    ratio = super_check(p, K)
    z, y = propose(p)
    assert len(z) == len(y) == len(p)
    assert min(y) > 0 and min(z) >= 0
    # A = I-P_int. Check Ay >= 1 componentwise with integers, then
    # bound the residual for z. A^(-1) is nonnegative by Theorem 3.
    worst = 0
    for i, row in enumerate(p):
        assert all(0 <= l <= h <= UNIT for l, h in row)
        assert y[i]*UNIT - sum(hi*v for (_, hi), v in zip(row[1:], y)) >= UNIT**2
        lo = (z[i]-row[0][1])*UNIT - sum(hi*x for (_, hi), x in zip(row[1:], z))
        hi = (z[i]-row[0][0])*UNIT - sum(l*x for (l, _), x in zip(row[1:], z))
        assert lo <= hi
        worst = max(worst, abs(lo), abs(hi))
    # |z_true-z| <= ||Az-p_0||_infinity y, all components.
    error = F(worst*y[0], UNIT**3)
    assert error < F(1, 10**20)
    u = F(9, 10)*(1-F(z[0], UNIT))
    return (u-F(9,10)*error)*(1-ratio), u+F(9,10)*error, error


def display(x, up=False, digits=16):
    y = x*10**digits
    n = ceil(y) if up else y.numerator//y.denominator
    assert 0 <= n < 10**digits
    return '0.'+str(n).zfill(digits)


def certify():
    a = (F(19,20), F(9,10), F(17,20))
    b = (a[0], a[2], a[1])
    c = tuple(reversed(a))
    signed = (F(9,10), F(4,5), F(2,5), F(19,20))
    laws = [[(F(1), s)] for s in (a, b, c)] + [
        [(F(1,3), a), (F(2,3), c)], [(F(1), signed)]]
    endpoints = [
        ('0.89381259606', '0.89381259608'),
        ('0.89062441681', '0.89062441683'),
        ('0.70521226964', '0.70521226966'),
        ('0.76502333737', '0.76502333739'),
        ('0.7546824417', '0.7546824420'),
        ('0.79995053448', '0.79995056983')]
    print('Fixed point fractional bits', BITS, flush=True)
    for i, (lower, upper) in enumerate(endpoints):
        if i < 5:
            n = 35000 if i < 4 else 45000
            lo, hi, radius = bounded(laws[i], n)
            assert radius <= (F('4.63e-12') if i < 4 else F('1.07e-10'))
        else:
            lo, hi, radius = exit_enclosure(512)
        print('Row', i+1, 'computed bounds', display(lo), display(hi, True),
              ('radius at most' if i < 5 else 'lower-exit solve error at most'),
              display(radius, True, 22), flush=True)
        assert F(lower) <= lo <= hi <= F(upper), (i+1, lower, upper)
    assert F(endpoints[0][0])-F(endpoints[1][1]) == F('0.00318817923')
    assert F(endpoints[0][1])-F(endpoints[1][0]) == F('0.00318817927')
    print('Verified all six enclosures and the cookie-order difference.')


if __name__ == '__main__':
    certify()
