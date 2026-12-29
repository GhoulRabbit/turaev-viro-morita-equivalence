"""Finite-field certificate for the figure-eight calculation in Section 9.

Python 3.10+, NumPy. Run without -O, in a directory with rows.json.
The companion order15.py checks the characteristic-zero identities.
Here v, y, z, s0, c0 are just chosen lifts of each ordered pair (x,b).
All contractions are over F_55021. A bar uses the transpose of A, never
a finite-field complex conjugation. The last two lists printed are
the residues with the two surgery normalizations.
"""
from itertools import product
import json
from math import isqrt
from pathlib import Path

import numpy as np

if not __debug__:
    raise RuntimeError("Run without -O to keep all exact assertions enabled.")

P, N = 55021, 15
Z = range(N)
I = range(N + 1)
# Slot N denotes the unit among constituents, or the one invertible
# channel (of the pair in question) among pair channels.
DATA = [
    # d, x, b, v, y, z, s0, c0
    (54120, 15043, 18723, 46974, 5537, 16495, 12884, 16920),
    (54120, 18723, 21255, 44801, 34721, 13086, 12884, 16920),
    (54120, 21255, 15043, 22419, 45402, 42448, 12884, 16920),
    (916, 18723, 15043, 4457, 12518, 9272, 3634, 16764),
    (916, 21255, 18723, 13698, 8993, 1103, 3634, 16764),
    (916, 15043, 21255, 23197, 40642, 36072, 3634, 16764),
]
EXPECTED = [
    # sum of invertible traces, t_X0, f, f/D, f/d^2
    (12075, 44853, 45158, 22547, 44261),
    (27980, 735, 53256, 43475, 11396),
    (7314, 29158, 52367, 5208, 10309),
    (31483, 37642, 35163, 43217, 23595),
    (16878, 29528, 6744, 45021, 31381),
    (43931, 6915, 34764, 5431, 23623),
]


def matrices(data):
    d, x, b, v, y, z, s0, c0 = data
    u = (1 + 5*x + 4*x*x + (2 + 4*x + x*x)*b) % P
    w = (22 + 57*x + 18*x*x + (8 + 23*x + 13*x*x)*b) % P
    h = (3 + x - 3*x*x + (1 - 2*x)*b) % P
    assert (x**3 - 4*x - 1) % P == (b*b + x*b + x*x - 4) % P == 0
    assert (6 - 4*x + 4*b - 3*x*x*b - d) % P == (d*d - N*d - 1) % P == 0
    assert (v*v - w - h*v) % P == (y*y - v*y + d) % P == (z*z - u*z + d) % P == 0
    assert s0*s0 % P == d and (c0*c0*d**3 - 1 - d*d) % P == 0
    coeff = json.loads(Path(__file__).with_name("rows.json").read_text(encoding="utf-8-sig"))
    assert len(coeff) == 7 and all(len(r) == 48 for m, r in coeff)
    basis = [a*j*k*t*g % P for a in (1, z) for j in (1, y)
             for k in (1, v) for t in (1, b) for g in (1, x, x*x)]
    row = [-1, -1] + [sum(a*t for a, t in zip(r, basis))*pow(m, -1, P) % P
                      for m, r in coeff]
    row += row[2:8][::-1]
    Q = [1, 1]
    for entry in row[2:]:
        Q.append(Q[-1]*entry % P)
    B = np.full((N, N), -1, dtype=np.int64)
    B[0, 0] = d - 2
    for i in range(1, N):
        for j in range(i + 1, N):
            value = Q[j]*pow(Q[i]*Q[j-i], -1, P) % P
            B[i, j], B[j, i] = value, d*pow(value, -1, P) % P
    assert B[3, 6] == y and B[5, 10] == z
    A = B*pow(d-1, -1, P) % P
    H = np.array([[sum(A[(i+l) % N, (j+l) % N]*A[i-l, j-l] for l in Z) % P
                   for j in Z] for i in Z], dtype=np.int64)
    return A, H


def crossings(H, d, c0):
    """E[a,b,p,r] is the coefficient from a,b to b,p in channel r."""
    E = np.zeros((16,)*4, dtype=np.int64)
    for a, b, p in product(I, repeat=3):
        if b == N:
            if a == p:
                E[a, b, p, a] = 1
        elif a == N or p == N:
            E[a, b, p, b] = -pow(d, -2, P) % P if a == p else c0
        else:
            mid = (a+p)*8 % N
            E[a, b, p, :N] = np.roll(H[b-mid], mid)
            if mid == b:
                E[a, b, p, N] = 1
    return E


def overlaps(A, d, s0):
    """U[a,b,c,r,q] = L_r^* R_q with total X_0."""
    U = np.zeros((16,)*5, dtype=np.int64)
    i, k = np.indices((N, N))
    b0 = pow(s0, -1, P)
    for a, b, c in product(I, repeat=3):
        block = U[a, b, c]
        if N not in (a, b, c):
            block[:N, :N] = A[(i+k-a-c) % N, (b-a-c) % N]
            if (b-a-c) % N == 0:
                block[N, :N] = block[:N, N] = b0
                block[N, N] = pow(d, -1, P)
        elif a == N and b != N and c != N:
            block[b, 0] = 1
        elif b == N and a != N and c != N:
            block[a, c] = 1
        elif c == N and a != N and b != N:
            block[0, b] = 1
        elif (a, b, c) == (N, N, 0):
            block[N, 0] = 1
        elif (a, b, c) == (N, 0, N):
            block[0, 0] = 1
        elif (a, b, c) == (0, N, N):
            block[0, N] = 1
    return U


def invertible_paths(a, b, c, j):
    """At most one left and right path for total alpha_j."""
    count = (a != N).astype(np.int64) + (b != N) + (c != N)
    diff = np.where(a == N, b, a) - np.where(c == N, b, c)
    ok = (count == 3) | ((count == 0) & (j == 0)) | ((count == 2) & ((diff-j) % N == 0))
    r = np.where(c != N, (c+j) % N, N)
    q = np.where(a != N, (a-j) % N, N)
    return r, q, ok


def figure_trace(E, Ec, U, Uc):
    """Contract the four crossings, summing q and w first.

    Arrays have signed 64-bit entries. Products are reduced before the
    next multiplication. A matrix-product entry sums <=16 products below
    P^2 and the final channel sum uses at most 256 such products. The
    remaining additions use Python integers or sums of <=16^4 residues.
    """
    a, b, c, p = np.indices((16,)*4).reshape(4, -1)
    noninvertible = 0
    for first in range(0, len(a), 1024):
        batch = slice(first, first+1024)
        i, j, k, t = a[batch], b[batch], c[batch], p[batch]
        # i,j,k,t are a,b,c,p in the paper. Last two axes are the
        # channels r,q or l,w in the corresponding overlap block.
        left = Uc[j, t, k]*Ec[i, t, k][:, None, :] % P
        right = Uc[i, k, t]*Ec[j, k, t][:, None, :] % P
        M = left @ U[j, i, t].swapaxes(1, 2) % P
        Mprime = right @ U[i, j, k].swapaxes(1, 2) % P
        terms = M*Mprime.swapaxes(1, 2) % P
        terms = terms*E[i, j, t][:, :, None] % P
        terms = terms*E[j, i, k][:, None, :] % P
        noninvertible += int((terms.sum((1, 2)) % P).sum())
    invertible = 0
    for j in Z:
        r, w, ok1 = invertible_paths(a, b, c, j)
        rr, q, ok2 = invertible_paths(b, p, c, j)
        l, qq, ok3 = invertible_paths(b, a, p, j)
        ll, ww, ok4 = invertible_paths(a, c, p, j)
        ok = ok1 & ok2 & ok3 & ok4
        assert ((r == rr) & (q == qq) & (l == ll) & (w == ww))[ok].all()
        terms = E[a, b, p, r]*Ec[a, p, c, q] % P
        terms = terms*E[b, a, c, l] % P
        terms = terms*Ec[b, c, p, w] % P
        invertible += int(terms[ok].sum())
    return invertible % P, noninvertible % P


def extra_checks(E, Ec, U, Uc, d):
    """Exact inverse and trace checks, plus one test vector per total."""
    for b, j in product(Z, repeat=2):
        size = N + int(b == j)
        pair = E[:size, b, :size, j]
        pairbar = Ec[:size, b, :size, j]
        assert np.array_equal(pair @ pairbar.T % P, np.eye(size, dtype=np.int64))
    for a, b, c in product(Z, repeat=3):
        size = N + int((a-b+c) % N == 0)
        block = U[a, b, c, :size, :size]
        blockbar = Uc[a, b, c, :size, :size]
        assert np.array_equal(block @ blockbar.T % P, np.eye(size, dtype=np.int64))

    a, b, c = np.indices((16,)*3)
    rg = np.random.default_rng(5656)
    traces = [0]*3
    multiplicities = []
    for j in [-1, *Z]:
        weight = N*d if j == -1 else 1
        if j >= 0:
            block = np.zeros_like(U)
            r, q, ok = invertible_paths(a, b, c, j)
            block[a, b, c, r, q] = ok
            U = Uc = block
        mask = U.any(-1)
        multiplicities.append(int(mask.sum()))

        def first(v, inverse=False):
            if inverse:
                return np.einsum("abcr,pabr->pacr", v, Ec) % P
            return np.einsum("abcr,abpr->bpcr", v, E) % P

        def second(v, inverse=False):
            tmp = np.einsum("abcr,abcrq->abcq", v, Uc) % P
            if inverse:
                out = np.einsum("abcq,pbcq->apbq", tmp, Ec) % P
            else:
                out = np.einsum("abcq,bcpq->acpq", tmp, E) % P
            return np.einsum("acpq,acprq->acpr", out, U) % P

        # Supplemental spot checks of braid actions, not used for the proof.
        v = rg.integers(P, size=(16,)*4, dtype=np.int64)*mask
        assert np.array_equal(first(first(v), True), v)
        assert np.array_equal(second(second(v), True), v)
        assert np.array_equal(first(second(first(v))), second(first(second(v))))

        # Traces of sigma_2^(-1) sigma_1, sigma_1, sigma_1^2 on three strands.
        i, k = np.indices((16, 16))
        part = E[i, i, k, :, None]*Ec[i, k, k, None, :] % P
        part = part*Uc[i, k, k] % P
        traces[0] += weight*int((part*U[i, i, k] % P).sum())
        ix = np.arange(16)
        traces[1] += weight*int((E[ix, ix, ix][:, None, :]*mask[ix, ix]).sum())
        pair = E[i, k, i]*E[k, i, k] % P
        traces[2] += weight*int((pair[:, :, None, :]*mask).sum())

    assert multiplicities[0] == 51528 and sum(multiplicities[1:]) == 51301
    assert (d**6 - 51528*N*d - 51301) % P == 0
    assert [t % P for t in traces] == [d*d % P, d**4 % P, d*d % P]


def evaluate(data):
    d, x, b, v, y, z, s0, c0 = data
    A, H = matrices(data)
    E, Ec = crossings(H, d, c0), crossings(H.T, d, c0)
    U, Uc = overlaps(A, d, s0), overlaps(A.T, d, s0)
    extra_checks(E, Ec, U, Uc, d)
    alpha, rho = figure_trace(E, Ec, U, Uc)
    f = (alpha + N*d*rho) % P
    return alpha, rho, f, f*pow(N*(1+d*d), -1, P) % P, f*pow(d, -2, P) % P


if __name__ == "__main__":
    assert all(P % k for k in range(2, isqrt(P)+1))
    roots = {x for x in range(P) if (x**3 - 4*x - 1) % P == 0}
    assert len(roots) == 3
    assert {row[1:3] for row in DATA} == {(a, b) for a in roots for b in roots if a != b}
    print("Prime =", P, "  Cubic roots =", sorted(roots))
    print("sum_alpha   t_X0   f   f/D   f/d^2")
    results = []
    for row in DATA:
        result = evaluate(row)
        print(*result, flush=True)
        results.append(result)
    assert results == EXPECTED
    assert all(len({row[k] for row in results}) == 6 for k in (2, 3, 4))
    print("All three columns separate the six reductions.")
    print("The inverse, dimension and auxiliary trace checks passed.")
    print("The sampled braid identities passed for all 16 total blocks in every row.")
    print("TV normalized by TV(S^3)=1/D:", [a[3] for a in results])
    print("TV normalized by TV(S^3)=1:  ", [a[2] for a in results])
