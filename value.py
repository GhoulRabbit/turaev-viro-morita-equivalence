"""Extra certificate for the exact figure-eight value.

Run with order15.py, figure8.py and rows.json in the same directory.
Only integer arithmetic is used. The four displayed primes have six
lifts each; no search for primes or approximate roots is needed.
"""
from itertools import permutations
from math import gcd, isqrt, prod
import figure8 as fig
import order15 as hi  # Runs the full characteristic-zero HI certificate first.


PRIMES = [
    (724913941, 621064431),
    (724620661, 32626423),
    (724481701, 274822098),
    (724341901, 360131266),
]


def bound():
    """Newton identities for each nonconstant off-diagonal entry of B."""
    n = hi.n
    trace = [sum(hi.mul(hi.mono(i), hi.mono(j))[j] for j in range(n))
             for i in range(n)]

    def tr(a):
        t = sum(v*w for v, w in zip(a.c, trace))
        assert t % a.e == 0
        return t // a.e

    def characteristic(a):
        c, s, power = [1], [0], hi.O
        for m in range(1, n+1):
            power = power*a
            s.append(tr(power))
            numerator = -sum(c[m-j]*s[j] for j in range(1, m+1))
            assert numerator % m == 0
            c.append(numerator//m)
        return c

    entries = {(a.c, a.e) for i, row in enumerate(hi.B) for j, a in enumerate(row)
               if i and j and i != j}
    for co, den in entries:
        c = characteristic(hi.Value(co, den))
        assert abs(c[-1]) == 1
        assert sum(abs(c[k])*256**(n-k) for k in range(1, n+1)) < 256**n
    product = prod(p for p, x in PRIMES)
    assert product**6 > 15**36 * 2**(3*(25+154))
    print("Characteristic polynomials checked:", len(entries))
    print("Integrality and the strict norm bound verified.", flush=True)


def specializations(p, root):
    assert p % 8 == 5 and gcd(p, 3413250*229) == 1
    assert all(p % t for t in range(2, isqrt(p)+1))
    assert 16*(p-1)**2 < 2**63  # also covers H's 15-term dot products

    def sqrt(n):
        n %= p
        t = pow(n, (p+3)//8, p)
        if t*t % p != n:
            t = t*pow(2, (p-1)//4, p) % p
        assert t*t % p == n
        return min(t, p-t)

    def roots(h, w):
        s = sqrt(h*h + 4*w)
        return sorted((h+t)*pow(2, -1, p) % p for t in (s, -s))

    triples = sorted([root] + roots(-root, 4-root*root))
    assert len(set(triples)) == 3
    assert all((t**3 - 4*t - 1) % p == 0 for t in triples)
    for x, b in permutations(triples, 2):
        d = (6-4*x+4*b-3*x*x*b) % p
        u = (1+5*x+4*x*x+(2+4*x+x*x)*b) % p
        w = (22+57*x+18*x*x+(8+23*x+13*x*x)*b) % p
        h = (3+x-3*x*x+(1-2*x)*b) % p
        v = roots(h, w)[0]
        y, z = roots(v, -d)[0], roots(u, -d)[0]
        s0, c0 = sqrt(d), sqrt((1+d*d)*pow(d, -3, p))
        yield d, x, b, v, y, z, s0, c0


def evaluate(data):
    d, x, b, v, y, z, s0, c0 = data
    A, H = fig.matrices(data)
    E, Ec = fig.crossings(H, d, c0), fig.crossings(H.T, d, c0)
    U, Uc = fig.overlaps(A, d, s0), fig.overlaps(A.T, d, s0)
    t_alpha, t_rho = fig.figure_trace(E, Ec, U, Uc)
    f = (t_alpha + 15*d*t_rho) % fig.P
    target = 13351 + 41220*x + 18840*x*x + (6240+22320*x+10185*x*x)*b
    assert f == target % fig.P
    return f


if __name__ == "__main__":
    bound()
    assert len({p for p, root in PRIMES}) == 4
    for p, root in PRIMES:
        fig.P = p
        results = [evaluate(data) for data in specializations(p, root)]
        assert len(results) == 6
        print("p =", p, "  f =", results, flush=True)
    print("All 24 reductions agree with the stated exact value.")
